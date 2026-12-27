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


from .typed_parser import *

import numpy
import re
import ast
from collections import namedtuple

from .mpi_command import default_mpi_command

def _set_nk(nk, nk0, nk1, nk2):
    if abs(nk0) + abs(nk1) + abs(nk2) == 0:
        # If one of nk0, nk1 and nk2 are set, use nk.
        nk0 = nk
        nk1 = nk
        nk2 = nk
    elif abs(nk0) + abs(nk1) + abs(nk2) > 0:
        # if any of nk0, nk1 and nk2 are set, use them.
        if nk0 * nk1 * nk2 == 0:
            # raise RuntimeError("Some of nk0, nk1 and nk2 are zero!")
            sys.exit(f"ERROR: Invalid values (nk0, nk1, nk2) = ({nk0}, {nk1}, {nk2}). nk0, nk1, nk2 must be all positive.")
    return nk0, nk1, nk2


def create_parser(target_sections=None):
    """
    Create a parser for all program options of DCore
    """
    if target_sections is None:
        parser = TypedParser(['mpi', 'model', 'pre', 'system', 'impurity_solver', 'control', 'post', 'post.anacont', 'post.anacont.pade', 'post.anacont.impurity_solver', 'post.anacont.spm', 'post.anacont.spm.solver', 'post.spectrum', 'post.check', 'bse', 'vertex', 'sparse_bse'])
    else:
        parser = TypedParser(target_sections)

    # tool is removed but read for warning
    parser.allow_undefined_options("tool")
    parser.allow_undefined_options("post.anacont.spm.solver")

    # [mpi]
    parser.add_option("mpi", "command", str, default_mpi_command, "Command for executing a MPI job. # will be relaced by the number of processes.")
    # [model]
    parser.add_option("model", "seedname", str, "dcore", "Name of the system. The model HDF5 file will be seedname.h5.")
    parser.add_option("model", "lattice", str, "chain",
                      'Chosen from "chain", "square", "cubic", "bethe", "wannier90", and "external"')
    parser.add_option("model", "t", float, 1.0, "Transfer integral (Nearest neighbor)")
    parser.add_option("model", "t'", float, 0.0, "Transfer integral (Second nearest)")
    parser.add_option("model", "nelec", float, 1.0, "Number of electrons per unit cell.")
    parser.add_option("model", "norb", str, "1",
                      "Number of orbitals at each inequivalent shell (integers separated by commas or spaces.)")
    parser.add_option("model", "ncor", int, 1, "Number of correlated shells in a unit cell (for lattice = wannier90).")
    parser.add_option("model", "corr_to_inequiv", str, "None",
                      "Mapping from correlated shells to equivalent shells (for lattice = wannier90)")
    parser.add_option("model", "bvec", str, "[(1.0,0.0,0.0),(0.0,1.0,0.0),(0.0,0.0,1.0)]", "Reciprocal lattice vectors in arbitrary unit.")
    parser.add_option("model", "nk", int, 8, "Number of *k* along each line. This automatically sets nk0=nk1=nk2=nk. This parameter and (nk0, nk1, nk2) are mutually exclusive.")
    parser.add_option("model", "nk0", int, 0, "Number of *k* along b_0 (for lattice = wannier90, external)")
    parser.add_option("model", "nk1", int, 0, "Number of *k* along b_1 (for lattice = wannier90, external)")
    parser.add_option("model", "nk2", int, 0, "Number of *k* along b_2 (for lattice = wannier90, external)")
    parser.add_option("model", "spin_orbit", bool, False, "Whether the spin-orbit case.")
    parser.add_option("model", "interaction", str, "kanamori",
                      'Chosen from "slater_uj", "slater_f", "kanamori", "respack", "file" (See below)')
    parser.add_option("model", "density_density", bool, False,
                      "If true, only the density-density part of the interaction is used (See below).")
    parser.add_option("model", "kanamori", str, "None",
                      "U (Diagonal Coulomb pot.), U\' (Off-diagonal Coulomb pot.) and J (Hund coupling) (See below).")
    parser.add_option("model", "slater_f", str, "None", "Angular momentum, Slater integrals F (See below).")
    parser.add_option("model", "slater_uj", str, "None", "Angular momentum, Slater integrals in U and J (See below).")
    parser.add_option("model", "slater_basis", str, "cubic", "Basis of the Slater interaction (See below).")
    parser.add_option("model", "interaction_file", str, "None", "list of filenames that contain U tensor for each inequivalent shell")
    parser.add_option("model", "local_potential_matrix", str, "None", "dict of {ish: 'filename'} to specify local potential matrix of ish-th shell")
    parser.add_option("model", "local_potential_factor", str, "1.0", "Prefactors to the local potential matrix (float or list with len=ncor)")

    # [pre]
    parser.add_option("pre", "skip_lattice", bool, False, "Skip generation of lattice model including H(k) in dcore_pre. If True, data in seedname.h5/dft_input are kept.")
    parser.add_option("pre", "skip_umat", bool, False, "Skip generation of U matrix in dcore_pre. If True, data in seedname.h5/DCore/Umat are kept.")
    parser.add_option("pre", "skip_local_potential", bool, False, "Skip generation of local potential in dcore_pre. If True, data in seedname.h5/DCore/LocalPotential are kept.")
    parser.add_option("pre", "overwrite", bool, True, "Whether seedname.h5 is overwritten. If False, the existing seedname.h5 is repalced.")

    # [system]
    parser.add_option("system", "beta", float, 1.0, "Inverse temperature. This parameter is overwritten, if T is given.")
    parser.add_option("system", "T", float, -1.0, "Temperature. If this parameter is given, beta is overwritten by 1/T.")
    parser.add_option("system", "n_iw", int, 2048, "Number of Matsubara frequencies")
    parser.add_option("system", "fix_mu", bool, False, "Whether or not to fix chemical potential to a given value.")
    parser.add_option("system", "mu", float, 0.0, "Initial chemical potential.")
    parser.add_option("system", "prec_mu", float, 0.0001,
                      "Threshold for calculating chemical potential with the bisection method.")
    parser.add_option("system", "with_dc", bool, False, "Whether or not to use double-counting (DC) correction (See below)")
    parser.add_option("system", "dc_type", str, 'HF_DFT', "Chosen from 'HF_DFT' (default), 'HF_imp', 'FLL'")
    parser.add_option("system", "dc_orbital_average", bool, False, "If true, the DC correction is averaged over orbitals in each shell. Off-diagonal components are dropped.")
    parser.add_option("system", "no_tail_fit", bool, False, "Compute Matsubara summation without fitting high-frequency moments.")
    parser.add_option("system", "mu_search", str, 'brent', "Method to adjust the chemical potential. Chosen from 'brent' (default; bracketing + Brent) or 'newton' (safeguarded Newton using the analytic dn/dmu; usually fewer density evaluations). 'newton' requires no_tail_fit=True.")
    parser.add_option("system", "basis", str, "matsubara",
                      "Basis for Matsubara-frequency handling: 'matsubara' (dense grid, default) or 'ir' (sparse-ir/IR basis). RESERVED: parsed but not yet wired to any computation.")
    parser.add_option("system", "ir_wmax", float, -1.0,
                      "Real-frequency cutoff wmax for the IR basis (used when basis='ir'). Must cover the full interacting spectral support, including Hubbard bands. Non-positive => auto (grid-edge fallback; warns). RESERVED: not yet wired.")
    parser.add_option("system", "ir_eps", float, 1e-10,
                      "Truncation tolerance for the IR basis (used when basis='ir'). RESERVED: not yet wired.")

    # [impurity_solver]
    parser.add_option("impurity_solver", "name", str, 'null',
                    "Name of impurity solver. Available options are null, TRIQS/cthyb, TRIQS/hubbard-I, ALPS/cthyb, ALPS/cthyb-seg, pomerol, HPhi, JO/cthyb-seg, scipy/sparse.")
    parser.add_option("impurity_solver", "basis_rotation", str, 'None', "You can specify either 'Hloc', 'None', or the location of a file.")
    parser.allow_undefined_options("impurity_solver")

    # [control]
    parser.add_option("control", "max_step", int, 100, "Maximum steps of DMFT loops")
    parser.add_option("control", "sigma_mix", float, 0.5, "Mixing parameter for self-energy")
    parser.add_option("control", "restart", bool, False,
                    "Whether or not restart from a previous calculation stored in a HDF file.")
    parser.add_option("control", "initial_static_self_energy", str, "None", "dict of {ish: 'filename'} to specify initial value of the self-energy of ish-th shell. The file format is the same as local_potential_matrix.")
    parser.add_option("control", "initial_self_energy", str, "None", "Filename containing initial self-energy in the same format as sigma.dat generated by dcore_check.")
    parser.add_option("control", "time_reversal", bool, False, "If true, an average over spin components are taken to set Sz = 0.")
    parser.add_option("control", "time_reversal_transverse", bool, False, "If true, the self-energy is symmetrized so that Sx=Sy=0.")
    parser.add_option("control", "symmetry_generators", str, 'None', "Generators for symmetrization of self-energy.")
    parser.add_option("control", "n_converge", int, 1, "The DMFT loop is terminated if the convergence criterion defined with converge_tol is satisfied n_converge times consecutively.")
    parser.add_option("control", "converge_tol", float, 0, "Tolerance in the convergence check. The chemical potential and the renormalization factor are examined.")

    # [post]
    # parser.add_option("post", "file_sigma_iw", str, "sigma_iw.npz", "Filename of the self-energy in Matsubara frequency")
    parser.add_option("post", "dir_post", str, "post", "Directory to which results of dcore_post are stored.")
    parser.add_option("post", "dir_work", str, "work/post", "Directory to which temporary files of dcore_post are stored.")

    # [post.check]
    parser.add_option("post.check", "omega_check", float, 0, "Maximum frequency for dcore_check. If not specified, a fixed number of Matsubara points are taken.")

    # [post.anacont]
    parser.add_option("post.anacont", "solver", str, "algorithm", "Algorithm for analytic continuation")
    parser.add_option("post.anacont", "omega_min", float, -1, "Minimum value of real frequency")
    parser.add_option("post.anacont", "omega_max", float, 1, "Max value of real frequency")
    parser.add_option("post.anacont", "Nomega", int, 100, "Number of real frequencies")
    parser.add_option("post.anacont", "show_result", bool, False, "plot result of analytic continuation")
    parser.add_option("post.anacont", "save_result", bool, False, "plot result of analytic continuation")

    # [post.anacont.pade]
    parser.add_option( "post.anacont.pade", "iomega_max", float, 0.0, "Cut-off frequency of the Matsubara frequency",)
    parser.add_option( "post.anacont.pade", "n_min", int, 0, "lower bound of the number of used Matsubara frequency",)
    parser.add_option( "post.anacont.pade", "n_max", int, 100000000, "upper bound of the number of used Matsubara frequency",)
    parser.add_option( "post.anacont.pade", "eta", float, 0.01, "Imaginary Frequency shift to avoid divergence",)

    # [post.anacont.impurity_solver]
    parser.add_option("post.anacont.impurity_solver", "eta", float, 0.01, "Imaginary part of the frequency, omega + i*eta. The spectrum is broadened by this value.")

    # [post.anacont.spm]
    parser.add_option("post.anacont.spm", "n_matsubara", int, 100000, "number of tau points")
    parser.add_option("post.anacont.spm", "n_tau", int, -1, "number of tau points")
    parser.add_option("post.anacont.spm", "n_tail", int, 10, "number of matsubara points for tail-fitting")
    parser.add_option("post.anacont.spm", "tail_order", int, 1, "highest order of 1/(i omega_n) in tail-fitting (1, 2 or 3)")
    parser.add_option("post.anacont.spm", "n_sv", int, 50, "number of singular values to be used")
    parser.add_option("post.anacont.spm", "lambda", float, 1e-5, "coefficient of L1 regularization")
    parser.add_option("post.anacont.spm", "positivity", str, "basis", "where the non-negativity of the spectral function is imposed: basis (expansion in the retained singular vectors) or grid (each energy)")
    parser.add_option("post.anacont.spm", "solver", str, "", "cvxpy solver for solving spm. Empty string means default solver of cvxpy (CLARABEL for positivity = grid).")
    parser.add_option("post.anacont.spm", "verbose_opt", bool, False, "show optimization progress")
    parser.add_option("post.anacont.spm", "show_fit", bool, False, "plot result of tail-fitting")

    # [post.anacont.spm.solver]
    # Nothing to add here
    # All parameters are passed to cvxpy solver

    # [post.spectrum]

    parser.add_option("post.spectrum", "nk_line", int, 8, "Number of *k* along each line")
    parser.add_option("post.spectrum", "knode", str, "[(G,0.0,0.0,0.0),(X,1.0,0.0,0.0)]",
                      "The name and the fractional coordinate of each k-node.")

    parser.add_option("post.spectrum", "broadening", float, 0.0, "An additional Lorentzian broadening")

    parser.add_option("post.spectrum", "nk_mesh", int, 0, "Number of k points along each axis for computation of A(k,omega) on a 3D mesh")
    parser.add_option("post.spectrum", "nk0_mesh", int, 0, "Number of k points along b_0 for computation of A(k,omega) on a 3D mesh")
    parser.add_option("post.spectrum", "nk1_mesh", int, 0, "Number of k points along b_1 for computation of A(k,omega) on a 3D mesh")
    parser.add_option("post.spectrum", "nk2_mesh", int, 0, "Number of k points along b_2 for computation of A(k,omega) on a 3D mesh")

    # [bse]
    parser.add_option("bse", "num_wb", int, 1, "Number of bosonic frequencies (>0)")
    parser.add_option("bse", "num_wf", int, 10, "Number of fermionic frequencies (>0)")
    parser.add_option("bse", "h5_output_file", str, 'dmft_bse.h5', "Output HDF5 file for bse data")
    parser.add_option("bse", "skip_X0q_if_exists", bool, False, "[NOT USED] Skip X_0(q) calc if file already exists", OptionStatus.RETIRED)
    parser.add_option("bse", "skip_X0q", bool, False, "Skip X_0(q) calc")
    parser.add_option("bse", "skip_Xloc", bool, False, "Skip X_loc calc (for RPA)")
    parser.add_option("bse", "save_chiloc", str, 'default', "Chosen from 'default', 'True', or 'False'. If True, chi_loc is saved to get better convergence against num_wf in ChiQ. But False is recommended for CTHYB segment algorithm. For 'default', True is set for pomerol solver, while False is set for JO/cthyb-seg and ALPS/cthyb-seg solvers.")
    parser.add_option("bse", "calc_only_chiloc", bool, False, "Calculate only chi_loc but no X_loc (for SCL, rRPA). Do not activate skip_Xloc when using this option.")
    parser.add_option("bse", "use_temp_file", bool, False, "Whether or not temporary file is used in computing X0_q. This option will reduce the memory footprints.")
    parser.add_option("bse", "X0q_qpoints_saved", str, 'quadrant', "Specifies for which q points X0q are saved in a HDF file. quadrant or path to a q_path.dat file.")
    parser.add_option("bse", "choice_X0loc", str, 'qsum', "How to compute X0_loc. 'qsum': by taking q-sum of X_0(q); 'imp': from G_imp. These are not equivalent if G_loc and G_imp are not equal.")

    return parser

def _cast_to_bool(p):
    if p is None:
        return False
    elif isinstance(p, str):
        return (p != 'None' and p != '')
    elif isinstance(p, bool):
        return p


def two_options_incompatible(params, option1, option2):
    if _cast_to_bool(params[option1[0]][option1[1]]) and _cast_to_bool(params[option2[0]][option2[1]]):
        # raise RuntimeError("[{}][{}] and [{}][{}] cannot be True at the same time!".format(option1[0], option1[1], option2[0], option2[1]))
        block1, param1 = option1
        block2, param2 = option2
        sys.exit(f"ERROR: [{block1}]{param1} and [{block2}]{param2} cannot be True at the same time.")


def check_option_choices(params, option, choices):
    block, param = option
    if params[block][param] not in choices:
        sys.exit(f"ERROR: [{block}]{param} must be chosen from {choices}. {repr(params[block][param])} was given.")


def parse_parameters(params):
    """
    Parse some parameters in a parameter

    :param params: dict (will be updated)
    :return:  None
    """

    if 'system' in params:
        if params['system']['T'] > 0:
            params['system']['beta'] = 1.0 / params['system']['T']
            params['system']['T'] = -1.0  # To make sure that only beta will be used in computations
        # .get + write-back so a legacy/pruned [system] without mu_search keeps
        # the historical Brent behavior instead of raising KeyError.
        mu_search = params['system'].get('mu_search', 'brent')
        params['system']['mu_search'] = mu_search
        if mu_search not in ('brent', 'newton'):
            sys.exit(f"ERROR: mu_search={mu_search!r} must be 'brent' or 'newton'.")
        # The 'newton' search adjusts mu using the Matsubara-summed charge, so it
        # requires no_tail_fit=True for consistency. That constraint is checked
        # where the search actually runs (SumkDFTWorkerGloc), so frontends that
        # only parse [system] but never adjust mu are unaffected.

    if 'control' in params:
        two_options_incompatible(params, ('control', 'restart'), ('control', 'initial_static_self_energy'))
        two_options_incompatible(params, ('control', 'initial_self_energy'), ('control', 'initial_static_self_energy'))

    if 'model' in params:
        ncor = params['model']['ncor']

        # Set [model][corr_to_inequiv] and [model][n_inequiv_shells]
        if params['model']['corr_to_inequiv'] == 'None':
            params['model']['corr_to_inequiv'] = numpy.arange(ncor)
            params['model']['n_inequiv_shells'] = ncor
        else:
            equiv_str_list = re.findall(r'[^\s,]+', params['model']['corr_to_inequiv'])
            corr_to_inequiv = numpy.array(list(map(int, equiv_str_list)))
            if len(corr_to_inequiv) != ncor:
                # raise RuntimeError("Invalid number of elements in corr_to_inequiv!")
                sys.exit(f"ERROR: corr_to_inequiv={params['model']['corr_to_inequiv']!r} must have ncor={params['model']['ncor']!r} entries.")
            params['model']['corr_to_inequiv'] = corr_to_inequiv

            # Check numerical values in corr_to_inequiv
            seq_array = numpy.unique(corr_to_inequiv)  # must be sequential
            if not numpy.array_equal(seq_array, numpy.arange(len(seq_array))):
                # raise RuntimeError('Elements of corr_to_inequiv must be in the range of [0, n_inequiv_shells-1]!')
                sys.exit(f"ERROR: Invalid value corr_to_inequiv={params['model']['corr_to_inequiv']}. Elements of corr_to_inequiv must be composed of sequential numbers, 0, 1, ...")
            params['model']['n_inequiv_shells'] = len(seq_array)

        # Set [model][norb_inequiv_sh]
        nsh = params['model']['n_inequiv_shells']
        params['model']['norb_inequiv_sh'] = numpy.array(list(map(int, re.findall(r'\d+', params['model']['norb']))))
        if len(params['model']['norb_inequiv_sh']) != nsh:
            # raise RuntimeError("Wrong number of entries in norb!")
            sys.exit(f"ERROR: norb={params['model']['norb']!r} must have n_inequiv_shells={nsh} entries.")
        for norb in params['model']['norb_inequiv_sh']:
            if norb <= 0:
                sys.exit(f"ERROR: Invalid value norb={params['model']['norb']}. All entries in norb must be positive.")

        # Set [model][norb_corr_sh]
        corr_to_inequiv = params['model']['corr_to_inequiv']
        params['model']['norb_corr_sh'] = numpy.array([params['model']['norb_inequiv_sh'][corr_to_inequiv[icrsh]] for icrsh in range(ncor)])

        # Set nk
        params['model']['nk0'], params['model']['nk1'], params['model']['nk2'] = \
            _set_nk(params['model']['nk'], params['model']['nk0'], params['model']['nk1'], params['model']['nk2'])
        params['model']['nkdiv'] = (params['model']['nk0'], params['model']['nk1'], params['model']['nk2'])
        del params['model']['nk']

    if 'mpi' in params:
        # Expand enviroment variables
        params['mpi']['command'] = os.path.expandvars(params['mpi']['command'])

    if 'tool' in params:
        new_params = {
            "nnode": ("", ""),
            "nk_line": ("post.spectrum", ""),
            "knode": ("post.spectrum", ""),
            "omega_min": ("post.anacont", ""),
            "omega_max": ("post.anacont", ""),
            "Nomega": ("post.anacont", ""),
            "broadening": ("post.spectrum", ""),
            "eta": ("post.anacont.pade", ""),
            "omega_pade": ("post.anacont.pade", "iomega_max"),
            "n_pade_min": ("post.anacont.pade", "n_min"),
            "n_pade_max": ("post.anacont.pade", "n_max"),
            "post_dir": ("post", "dir_post"),
            "omega_check": ("post.check", ""),
            "nk_mesh": ("post.spectrum", ""),
            "nk0_mesh": ("post.spectrum", ""),
            "nk1_mesh": ("post.spectrum", ""),
            "nk2_mesh": ("post.spectrum", ""),
        }
        print('ERROR: [tool] is removed.')
        for k in params['tool'].keys():
            if k in new_params:
                new_section = new_params[k][0]
                new_key = new_params[k][1]
                if new_section == "":
                    print(f'       {k} is removed.')
                if new_key == "":
                    print(f'       {k} is moved to [{new_section}]')
                else:
                    print(f'       {k} is moved to [{new_section}] as {new_key}')
        sys.exit(1)

    if 'post.anacont' in params:
        wmin = params['post.anacont']['omega_min']
        wmax = params['post.anacont']['omega_max']
        wnum = params['post.anacont']['Nomega']
        if wmin >= wmax:
            sys.exit(f"ERROR: omega_min={wmin} must be less than omega_max={wmax}.")
        if wnum <= 0:
            sys.exit(f"ERROR: Nomega={wnum} must be a positive integer.")

    if 'post.anacont.pade' in params:
        if params['post.anacont.pade']['iomega_max'] < 0:
            sys.exit(f"ERROR: iomega_max={params['post.anacont.pade']['iomega_max']} must be a positive float.")
        if params['post.anacont.pade']['n_min'] < 0:
            sys.exit(f"ERROR: n_min={params['post.anacont.pade']['n_min']} must be a positive integer.")
        if params['post.anacont.pade']['n_max'] < params['post.anacont.pade']['n_min']:
            sys.exit(f"ERROR: n_max={params['post.anacont.pade']['n_max']} must be greater than or equals to n_min={params['post.anacont.pade']['n_min']}.")

    if 'post.anacont.impurity_solver' in params:
        eta = params['post.anacont.impurity_solver']['eta']
        if eta <= 0:
            sys.exit(f"ERROR: eta={eta} must be a positive float.")

    if 'post.anacont.spm' in params:
        if params['post.anacont.spm']['n_matsubara'] <= 0:
            sys.exit(f"ERROR: n_matsubara={params['post.anacont.spm']['n_matsubara']} must be a positive integer.")
        if params['post.anacont.spm']['n_tail'] <= 0:
            sys.exit(f"ERROR: n_tail={params['post.anacont.spm']['n_tail']} must be a positive integer.")
        if params['post.anacont.spm']['n_sv'] <= 0:
            sys.exit(f"ERROR: n_sv={params['post.anacont.spm']['n_sv']} must be a positive integer.")
        if params['post.anacont.spm']['lambda'] < 0:
            sys.exit(f"ERROR: lambda={params['post.anacont.spm']['lambda']} must be a non-negative float.")

    if 'bse' in params:
        two_options_incompatible(params, ('bse', 'skip_Xloc'), ('bse', 'calc_only_chiloc'))

        check_option_choices(params, ('bse', 'save_chiloc'), ['default', 'True', 'False'])
        check_option_choices(params, ('bse', 'choice_X0loc'), ['qsum', 'imp'])


def parse_knode(knode_string):
    """
    Parse knode

    Parameters
    ----------
    knode_string
        (label, k0, k1, k2) in the fractional coordinate

    Returns
    -------
    knode list of KNode

    """

    KNode = namedtuple('KNode', ('kvec', 'label'))

    # TODO : use ast.literal_eval and assert
    knode_list = re.findall(r'\(\w+,\s*-?\s*\d+\.?\d*,\s*-?\s*\d+\.?\d*,\s*-?\s*\d+\.?\d*\)', knode_string.replace(" ", ""))
    knode = []
    try:
        for _list in knode_list:
            _knode = [w for w in re.split(r'[)(,]', _list) if len(w) > 0]
            knode.append(KNode(label = _knode[0], kvec = numpy.array(list(map(float, _knode[1:4])))))
    except RuntimeError:
        # raise RuntimeError("Error ! Format of knode is wrong.")
        sys.exit(f"ERROR: Cannot parse knode={knode_string}. knode must be a list of (str, float, float, float).")
    return knode


def parse_bvec(bvec_string):
    """
    Parse bvec

    Parameters
    ----------
    bvec_string
        [(b0x, b0y, k0z),(b1x, b1y, k1z),(b2x, b2y, k2z)]

    Returns
    -------
    bvec numpy.ndarray shape=(3,3)
    Each "row" vector corresponds to a reciprocal vector.

    """

    #bvec_list = re.findall(r'\(\s*-?\s*\d+\.?\d*,\s*-?\s*\d+\.?\d*,\s*-?\s*\d+\.?\d*\)', p["model"]["bvec"])
    try:
        bvec_list = ast.literal_eval(bvec_string)
        # if isinstance(bvec_list, list) and len(bvec_list) == 3:
        assert isinstance(bvec_list, (list, tuple)), f"type(bvec)={type(bvec_list)}"
        bvec = numpy.array(bvec_list, dtype=float)
        assert bvec.shape == (3,3), f"bvec.shape={bvec.shape}"
    except Exception as e:
        print(e)
        sys.exit(f"ERROR: Unable to parse bvec={bvec_string}. bvec must be a double list of shape (3, 3).")
    return bvec


def parse_save_chiloc(save_chiloc_in, default : bool):
    assert save_chiloc_in in ('default', 'True', 'False')
    if save_chiloc_in == 'default':
        save_chiloc = default
    else:
        save_chiloc = save_chiloc_in == 'True'  # convert str to bool
    return save_chiloc


def delete_parameters(p, block, delete=None, retain=None):
    """
    Delete parameters
    """

    assert block in p
    assert (delete is None and retain is not None) or (delete is not None and retain is None)

    if delete is not None:
        assert isinstance(delete, (list, tuple))
        for key in delete:
            assert isinstance(key, str)
            del p[block][key]  # Delete an entry

    elif retain is not None:
        assert isinstance(retain, (list, tuple))
        for key in retain:
            assert isinstance(key, str)
            assert key in p[block]
        # Replace with a new dict
        assert type(p[block]) == dict  # exclude OrderedDict
        p[block] = {key: value for key, value in p[block].items() if key in retain}

    else:
        raise Exception("Here should not be reached")


def print_parameters(p):
    """
    Print parameters
    """
    assert isinstance(p, dict)

    # print("\n  @ Parameter summary\n")
    # for block, params in p.items():
    #     print(f"    [{block}]")
    #     for k, v in params.items():
    #         print(f"      {k} = {v!r}")
    #     print("")

    print("\n==========================================================")
    print("Parameter summary\n")
    for block, params in p.items():
        print(f"  [{block}]")
        for k, v in params.items():
            print(f"    {k} = {v!r}")
        print("")
    print("End of parameter summary")
    print("==========================================================")
