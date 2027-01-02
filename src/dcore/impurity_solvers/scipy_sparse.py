#
# DCore -- Integrated DMFT software for correlated electrons
# Copyright (C) 2017 The University of Tokyo
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
import numpy
from itertools import product
import os
import sys
from collections import namedtuple
import shlex
import json
import ast

from dcore._dispatcher import *

from ..tools import make_block_gf, launch_mpi_subprocesses, extract_H0, extract_bath_params, expand_path
from .base import SolverBase
from ..program_options import parse_save_chiloc
from .pomerol import assign_from_numpy_array


# Default upper limit of the number of BLAS threads of the solver subprocess (see blas_env)
DEFAULT_MAX_BLAS_THREADS = 4


def blas_env(omp_num_threads=None, max_threads=DEFAULT_MAX_BLAS_THREADS):
    """
    Environment for the solver subprocess with OMP_NUM_THREADS set.

    The dense diagonalization (scipy.linalg.eigh) uses a multithreaded BLAS/LAPACK.
    When the cores are shared with other jobs, a BLAS using all cores can be slowed
    down by orders of magnitude (observed with OpenBLAS on a loaded 12-core node:
    14 s with 12 threads vs 0.15 s with 4 threads for a 924-dim. matrix),
    while more than a few threads give only a small gain on an idle node.

    OMP_NUM_THREADS: omp_num_threads (argument) > OMP_NUM_THREADS in the environment
                     > min(available cores, max_threads).
    Library-specific variables such as OPENBLAS_NUM_THREADS or MKL_NUM_THREADS, if set,
    take precedence in the respective library and are not changed.
    """
    env = dict(os.environ)
    if omp_num_threads is not None:
        if int(omp_num_threads) < 1:
            raise ValueError("omp_num_threads must be a positive integer, got {}".format(omp_num_threads))
        env['OMP_NUM_THREADS'] = str(int(omp_num_threads))
    elif 'OMP_NUM_THREADS' not in env:
        try:
            n_cores = len(os.sched_getaffinity(0))
        except AttributeError:
            n_cores = os.cpu_count() or 1
        env['OMP_NUM_THREADS'] = str(max(1, min(n_cores, max_threads)))
    return env


class ScipySolver(SolverBase):

    def __init__(self, beta, gf_struct, u_mat, n_iw=1025):
        """
        Initialize the solver.
        """

        super(ScipySolver, self).__init__(beta, gf_struct, u_mat, n_iw)

    def solve(self, rot, mpirun_command, params_kw):
        """
        In addition to the parameters described in the docstring of SolverBase,
        one can pass solver-dependent parameters using params_kw. For example,
          exec_path : str, path to an executable, mandatory
          dry_run   : bool, actual computation is not performed if dry_run is True, optional
        """

        # (1) Set configuration for the impurity solver
        # input:
        #   self.beta
        #   self.set_G0_iw
        #   self.u_mat
        #
        # Additionally, the following variables may be used:
        #   self.n_orb
        #   self.n_flavor
        #   self.gf_struct
        #   self.use_spin_orbit

        # print("params_kw =", params_kw)
        # exec_path = expand_path(params_kw['exec_path'])
        exec_path = os.path.join(os.path.dirname(__file__), 'scipy_sparse_main.py')
        # check_version(mpirun_command, exec_path)

        # bath fitting
        n_bath = params_kw.get('n_bath', 0)  # 0 for Hubbard-I approximation
        ph_symmetric = params_kw.get('ph_symmetric', False)
        fit_params = {}
        for key in ['fit_gtol', 'fit_seed', 'n_fit']:
            if key in params_kw:
                fit_params[key] = params_kw[key]

        n_sites = self.n_orb + n_bath

        # parameters from input
        n_eigen = params_kw.get('n_eigen', 100)  # number of eigenstates to be computed
        dim_full_diag = params_kw.get('dim_full_diag', 10000)
        weight_threshold = params_kw.get('weight_threshold', 1e-6)
        ncv = params_kw.get('ncv', None)
        # np = params_kw.get('np', 1)  # MPI
        eigen_solver = params_kw.get('eigen_solver', 'eigsh')
        gf_solver = params_kw.get('gf_solver', 'bicgstab')
        # gf_rtol = params_kw.get('gf_rtol', 1e-5)
        # gf_atol = params_kw.get('gf_atol', 0.0)
        check_n_eigen = params_kw.get('check_n_eigen', True)
        check_orthonormality = params_kw.get('check_orthonormality', True)
        gpu = params_kw.get('gpu', False)
        # Hidden option: LAPACK driver for the CPU full diagonalization (scipy.linalg.eigh).
        eigh_driver = params_kw.get('eigh_driver', 'evr')
        omp_num_threads = params_kw.get('omp_num_threads', None)

        # convert particle_numbers to a list
        particle_numbers_in = params_kw.get('particle_numbers', 'auto')
        if particle_numbers_in in ('auto', 'all'):
            particle_numbers = particle_numbers_in
        else:
            try:
                particle_numbers = ast.literal_eval(particle_numbers_in)
                assert isinstance(particle_numbers, (list, tuple))
            except:
                print(f"Error in parsing particle_numbers={particle_numbers_in!r}", file=sys.stderr)
                print(f"Allowed inputs are 'auto', 'all', or '[1,2,3]' etc.", file=sys.stderr)
                sys.exit(1)

        # fixed parameters
        file_input = "input.in"
        file_h0 = "h0.in"
        file_umat = "umat.in"
        # file_gf = "gf.dat"

        params_solver = {
            'n_sites': n_sites,
            'n_flavors': int(self.n_flavors),  # avoid error in json.dump (*)
            'n_orb': self.n_orb,
            'beta': self.beta,
            'n_eigen': n_eigen,  # number of eigenstates to be computed
            'flag_spin_conserve': 1 if not self.use_spin_orbit else 0,
            'file_h0': file_h0 + '.npy',
            'file_umat': file_umat + '.npy',
            'flag_gf': 1,
            # 'file_gf': file_gf,
            'n_iw': self.n_iw,
            'n_bath': n_bath,
            'dim_full_diag': dim_full_diag,
            'particle_numbers': particle_numbers,
            'weight_threshold': weight_threshold,
            'ncv': ncv,
            'eigen_solver': eigen_solver,
            'gf_solver': gf_solver,
            # 'gf_rtol': gf_rtol,
            # 'gf_atol': gf_atol,
            'check_n_eigen' : check_n_eigen,
            'check_orthonormality' : check_orthonormality,
            'gpu': bool(gpu),
            'eigh_driver': eigh_driver,
        }

        # two-particle quantities (set by calc_Xloc_ph / calc_Xloc_ph_sparse)
        for key in ['g2_mode', 'g2_num_wf', 'g2_num_wb', 'g2_file_freqs', 'chiloc_num_wb']:
            if params_kw.get(key, None) is not None:
                params_solver[key] = params_kw[key]
        # real-frequency self-energy
        calc_Sigma_w = params_kw.get('calc_Sigma_w', False)
        if calc_Sigma_w:
            eta = params_kw.get('eta', 0.01)
            params_solver.update({
                'omega_min': params_kw['omega_min'],
                'omega_max': params_kw['omega_max'],
                'n_omega': params_kw['n_omega'],
                'eta': eta,
                'ncv_omega': params_kw.get('ncv_omega', 500),
            })
        params_solver['g2_weight_threshold'] = params_kw.get('g2_weight_threshold', 1e-10)
        params_solver['g2_max_block_dim'] = params_kw.get('g2_max_block_dim', 5000)
        params_solver['chiloc_method'] = params_kw.get('chiloc_method', 'auto')
        params_solver['chiloc_rtol'] = params_kw.get('chiloc_rtol', 1e-10)
        params_solver['chiloc_weight_threshold'] = params_kw.get('chiloc_weight_threshold', 1e-6)
        # (*) TypeError: Object of type int64 is not JSON serializable

        with open(file_input, "w") as f:
            json.dump(params_solver, f, indent=2)

        # -------------------------------------------------------------------------

        # (1a) If H0 is necessary:
        # Non-interacting part of the local Hamiltonian including chemical potential
        # Make sure H0 is hermite.
        # Ordering of index in H0 is spin1, spin1, ..., spin2, spin2, ...
        h0_mat = extract_H0(self._G0_iw, self.block_names)
        assert h0_mat.shape == (self.n_flavors, self.n_flavors)

        # (1b) If Delta(iw) and/or Delta(tau) are necessary:
        # Compute the hybridization function from G0:
        #     Delta(iwn_n) = iw_n - H0 - G0^{-1}(iw_n)
        # H0 is extracted from the tail of the Green's function.
        self._Delta_iw = delta(self._G0_iw)

        n_bath_so = n_bath
        if self.use_spin_orbit:
            n_bath_so *= 2  # for up and down spins

        bath_levels, bath_hyb = extract_bath_params(self._Delta_iw, self.beta, self.block_names, n_bath_so, ph_symmetric=ph_symmetric, **fit_params)
        assert bath_levels.shape == (2*n_bath,)
        assert bath_hyb.shape == (self.n_flavors, 2*n_bath)

        # Construct (impurity + bath) Hamiltonian matrix of size (L1+L2) times (L1+L2)
        L1 = self.n_flavors
        L2 = 2*n_bath
        h0_full = numpy.zeros((L1 + L2, L1 + L2), dtype=complex)
        h0_full[0:L1, 0:L1] = h0_mat
        h0_full[0:L1, L1:L1+L2] = bath_hyb
        h0_full[L1:L1+L2, 0:L1] = bath_hyb.conj().T
        h0_full[L1:L1+L2,L1:L1+L2] = numpy.diag(bath_levels)

        # Save H0
        numpy.save(file_h0, h0_full)

        # (1c) Set U_{ijkl} for the solver

        # Save U_{ijkl}
        numpy.save(file_umat, self.u_mat)

        # -------------------------------------------------------------------------

        # (2) Run a working horse
        print("\nSolving the impurity problem...")
        with open('./stdout.log', 'w') as output_f:
            # launch_mpi_subprocesses(mpirun_command, [exec_path, file_input], output_f)
            env = blas_env(omp_num_threads)
            print(f"  OMP_NUM_THREADS={env['OMP_NUM_THREADS']}")
            launch_mpi_subprocesses("", [sys.executable, exec_path, file_input], output_f, env=env)

        print("\nFinish impurity problem")

        # -------------------------------------------------------------------------

        # (3) Copy results into
        #   self._Sigma_iw
        #   self._Gimp_iw

        # Load Gf(iw)
        gf = np.load("gf.npy")
        assert gf.shape == (self.n_flavors, self.n_flavors, self.n_iw)
        assert gf.dtype == complex

        if not self.use_spin_orbit:
            gf = gf.reshape((2, self.n_orb, 2, self.n_orb, self.n_iw))
            gf = numpy.einsum("sisjw->sijw", gf)  # delete spin off-diagonal elements
            assert gf.shape == (2, self.n_orb, self.n_orb, self.n_iw)
        else:
            gf = gf.reshape((1, self.n_flavors, self.n_flavors, self.n_iw))
        assign_from_numpy_array(self._Gimp_iw, gf, self.block_names)

        # Compute Sigma_iw
        # NOTE:
        #   compute G0(iw) from h0_mat instead of using self._G0_iw, because
        #   self._G0_iw includes more information than that passed to the
        #   solver (see extract_H0 for details).

        # Rearrange indices (imp_up, imp_dn, bath_up, bath_dn) --> (imp_up, bath_up, imp_dn bath_dn)
        # A single block (spin-orbit) is not rearranged, because the impurity orbitals should come first.
        index_order =  list(range(self.n_orb))                                      # imp_up
        index_order += list(range(2*self.n_orb, 2*self.n_orb + n_bath))             # bath_up
        index_order += list(range(self.n_orb, 2*self.n_orb))                        # imp_dn
        index_order += list(range(2*self.n_orb + n_bath, 2*self.n_orb + 2*n_bath))  # bath_dn
        index_order = numpy.array(index_order)
        h0_updn = h0_full if self.use_spin_orbit else h0_full[index_order, :][:, index_order]

        # Cut H0 into block structure
        n_block = len(self.gf_struct)
        n_inner = h0_full.shape[0] // n_block
        h0_block = [h0_updn[s*n_inner:(s+1)*n_inner, s*n_inner:(s+1)*n_inner] for s in range(n_block)]

        # Construct G0 including bath sites
        bath_names = [ "bath" + str(i_bath) for i_bath in range(n_bath_so)]
        gf_struct_full = { block: list(inner_names) + bath_names for block, inner_names in list(self.gf_struct.items())}
        g0_full = make_block_gf(GfImFreq, gf_struct_full, self.beta, self.n_iw)
        g0_full << iOmega_n
        for i, block in enumerate(self.block_names):
            g0_full[block] -= h0_block[i]
        g0_full.invert()

        # Project G0 onto impurity site
        g0_imp = make_block_gf(GfImFreq, self.gf_struct, self.beta, self.n_iw)
        for block in self.block_names:
            for o1, o2 in product(self.gf_struct[block], repeat=2):
                g0_imp[block].data[:, o1, o2] = g0_full[block].data[:, o1, o2]

        self._Sigma_iw << inverse(g0_imp) - inverse(self._Gimp_iw)

        # Compute Sigma_w on omega + i*eta in the same way
        if calc_Sigma_w:
            gf_w = np.load("gf_w.npy")
            mesh_w = MeshReFreq(params_kw['omega_min'], params_kw['omega_max'], params_kw['n_omega'])
            z = numpy.array(list(mesh_w.values())) + 1j * eta
            assert gf_w.shape == (self.n_flavors, self.n_flavors, z.size)

            # Error due to the finite number of Lanczos steps
            gf_w_error = np.load("gf_w_error.npy") / abs(gf_w).max()
            print(f"  Estimated relative error of G(w): {gf_w_error:.1e}")
            if gf_w_error > 1e-2:
                print("  WARNING: The real-frequency Green's function is not converged. Increase ncv_omega{int}"
                      f" (currently {params_solver['ncv_omega']}) in [impurity_solver], or eta.")

            sigma_w = []
            for i, block in enumerate(self.block_names):
                n_imp = self.n_flavors // n_block
                imp = slice(i * n_imp, (i + 1) * n_imp)
                g_inv = numpy.linalg.inv(gf_w[imp, imp, :].transpose([2, 0, 1]))
                g0 = numpy.linalg.inv(z[:, None, None] * numpy.identity(n_inner) - h0_block[i])
                g0_inv = numpy.linalg.inv(g0[:, :n_imp, :n_imp])
                sigma_w.append(GfReFreq(mesh=mesh_w, data=g0_inv - g_inv))
            self._Sigma_w = BlockGf(name_list=self.block_names, block_list=sigma_w, make_copies=False)

    @classmethod
    def is_gf_realomega_available(cls):
        return True

    @staticmethod
    def _g2_params(params_kw):
        params = dict(params_kw)
        # The disconnected part of X_loc is subtracted using Gimp in dcore_bse.
        # Use the same Boltzmann-weight cutoff for Gimp as for X_loc unless specified.
        # Sectors are selected ('auto') with weight_threshold; it must not be looser
        # than g2_weight_threshold, otherwise thermal sectors may be missing.
        params.setdefault('g2_weight_threshold', 1e-10)
        params['weight_threshold'] = min(params.get('weight_threshold', params['g2_weight_threshold']),
                                         params['g2_weight_threshold'])
        return params

    @staticmethod
    def _load_dict(name):
        keys = numpy.load(name + "_keys.npy")
        data = numpy.load(name + ".npy")
        return {tuple(int(i) for i in k): data[n] for n, k in enumerate(keys)}

    def calc_Xloc_ph(self, rot, mpirun_command, num_wf, num_wb, params_kw, only_chiloc=None):
        """
        Compute local G2 in p-h channel by exact diagonalization (Lehmann representation)

        For details, see SolverBase.calc_Xloc_ph.
        X_loc includes the disconnected part, as in the pomerol solver.
        params_kw may contain 'only_chiloc' (bool, default False) and
        'save_chiloc' ('default', 'True' or 'False'; 'default' means True).
        The optional argument only_chiloc, if given, overrides params_kw['only_chiloc']
        (for callers that pass it as the 6th positional argument, e.g. dcore_chiq of ChiQ).
        """
        if only_chiloc is None:
            only_chiloc = params_kw.get('only_chiloc', False)
        only_chiloc = bool(only_chiloc)
        save_chiloc = parse_save_chiloc(params_kw.get('save_chiloc', 'default'), default=True)

        params = self._g2_params(params_kw)
        if only_chiloc:
            print("\n Calc only chi_loc (X_loc is not computed)\n")
            params['g2_mode'] = None
        else:
            params['g2_mode'] = 'box'
            params['g2_num_wf'] = num_wf
            params['g2_num_wb'] = num_wb
        compute_chiloc = (save_chiloc or only_chiloc) and num_wb > 0
        params['chiloc_num_wb'] = num_wb if compute_chiloc else 0

        self.solve(rot, mpirun_command, params)

        xloc = None if only_chiloc else self._load_dict("xloc")
        chiloc = self._load_dict("chiloc") if compute_chiloc else None
        return xloc, chiloc

    def calc_Xloc_ph_sparse(self, rot, mpirun_command, wsample_ph, num_wb, params_kw):
        """
        Compute X_loc(m, n, n') in p-h channel only for specified frequency points
        and chi_loc (if num_wb > 0)

        For details, see SolverBase.calc_Xloc_ph_sparse.
        Two forms of wsample_ph are accepted:
          - a tuple (wf1, wf2, wb) of three integer arrays of the same length N, where
            fermionic/bosonic frequencies are indexed by odd/even integers,
            i.e., nu = pi * wf1 / beta, Omega = pi * wb / beta
            (the same convention as PomerolSolver.calc_G2loc_ph_sparse);
          - a numpy.ndarray of shape (N, 3) whose rows are (wb, wf1, wf2) in Matsubara
            indices, i.e., nu = (2*wf1+1) pi / beta, Omega = 2 wb pi / beta
            (the form generated by dcore_bse.gen_sparse_freqs).
        params_kw may contain 'only_chiloc' and 'save_chiloc' (see calc_Xloc_ph).
        Returns dicts whose values are arrays of shape (N,) [X_loc] and (num_wb,) [chi_loc].
        """
        if isinstance(wsample_ph, numpy.ndarray) and wsample_ph.ndim == 2 and wsample_ph.shape[1] == 3:
            m_wb, m_wf1, m_wf2 = (numpy.asarray(w, dtype=int) for w in wsample_ph.T)
        else:
            wf1, wf2, wb = (numpy.asarray(w, dtype=int) for w in wsample_ph)
            assert numpy.all(wf1 % 2 != 0) and numpy.all(wf2 % 2 != 0) and numpy.all(wb % 2 == 0)
            m_wb, m_wf1, m_wf2 = wb // 2, (wf1 - 1) // 2, (wf2 - 1) // 2
        file_freqs = os.path.abspath("freqs_g2.npy")
        # (wb, wf1, wf2) in Matsubara indices: nu = (2n+1)pi/beta, Omega = 2m pi/beta
        numpy.save(file_freqs, numpy.array([m_wb, m_wf1, m_wf2]))

        only_chiloc = bool(params_kw.get('only_chiloc', False))
        save_chiloc = parse_save_chiloc(params_kw.get('save_chiloc', 'default'), default=True)
        compute_chiloc = (save_chiloc or only_chiloc) and num_wb > 0

        params = self._g2_params(params_kw)
        if only_chiloc:
            params['g2_mode'] = None
        else:
            params['g2_mode'] = 'sparse'
            params['g2_file_freqs'] = file_freqs
        params['chiloc_num_wb'] = num_wb if compute_chiloc else 0

        self.solve(rot, mpirun_command, params)

        xloc = None if only_chiloc else self._load_dict("xloc")
        chiloc = self._load_dict("chiloc") if compute_chiloc else None
        return xloc, chiloc

    def name(self):
        return "scipy/sparse"
