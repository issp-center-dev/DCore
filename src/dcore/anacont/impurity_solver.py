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
"""
Real-frequency self-energy calculated directly by the impurity solver (no analytic continuation)
"""
import os
import sys

from dcore.dmft_core import DMFTCoreSolver, _load_symm_generators
from dcore.impurity_solvers import solver_classes
from dcore.program_options import create_parser, parse_parameters
from dcore.symmetrizer import pm_symmetrizer
from dcore.tools import symmetrize


def _symmetrize(solver, params_control, Sigma_sh):
    """Symmetrize the self-energy of each shell in the same way as in the DMFT iteration"""
    dim_sh = [solver.inequiv_shell_info(ish)["block_dim"] for ish in range(solver.n_inequiv_shells)]
    generators = _load_symm_generators(params_control["symmetry_generators"], solver.use_spin_orbit, dim_sh)
    results = []
    for ish, Sigma in enumerate(Sigma_sh):
        if params_control["time_reversal"]:
            norb = solver.inequiv_shell_info(ish)["num_orb"]
            Sigma = pm_symmetrizer(norb, solver.use_spin_orbit, params_control["time_reversal_transverse"])(Sigma)
        if len(generators[ish]) > 0:
            Sigma = symmetrize(Sigma, generators[ish])
        results.append(Sigma)
    return results


def anacont(inifile, mesh_w, num_processes=1):
    """
    Solve the impurity models once more, starting from the results of the last DMFT iteration,
    and return the self-energy on omega + i*eta. The results of dcore are not changed.
    """
    parser = create_parser(["model", "system", "impurity_solver", "control", "mpi", "post.anacont.impurity_solver"])
    parser.read(inifile)
    params = parser.as_dict()
    parse_parameters(params)

    solver_name = params["impurity_solver"]["name"]
    if not solver_classes[solver_name].is_gf_realomega_available():
        sys.exit(f"ERROR: impurity solver {solver_name} does not calculate real-frequency quantities.")

    # DMFTCoreSolver creates the file if it does not exist
    output_file = params["model"]["seedname"] + ".out.h5"
    if not os.path.exists(output_file):
        sys.exit(f"ERROR: {output_file} not found. Run dcore before dcore_anacont.")

    params["impurity_solver"]["eta{float}"] = params["post.anacont.impurity_solver"]["eta"]
    params["mpi"]["num_processes"] = num_processes

    solver = DMFTCoreSolver(params["model"]["seedname"], params, read_only=True, restart=True)
    Gloc_iw_sh, _, _ = solver.calc_Gloc()
    omega = list(mesh_w.values())
    mesh = (omega[0], omega[-1], len(omega))
    Sigma_iw_sh, _, Sigma_w_sh = solver.solve_impurity_models(Gloc_iw_sh, "_real_frequency", mesh=mesh)

    if any(Sigma_w is None for Sigma_w in Sigma_w_sh):
        sys.exit(f"ERROR: impurity solver {solver_name} did not return the real-frequency self-energy.")
    Sigma_iw_sh = _symmetrize(solver, params["control"], Sigma_iw_sh)
    Sigma_w_sh = _symmetrize(solver, params["control"], Sigma_w_sh)

    # The impurity problem has been solved once more. The change is small if the DMFT iteration has converged.
    diff = max(abs(new[spin].data - old[spin].data).max()
               for new, old in zip(Sigma_iw_sh, solver.Sigma_iw_sh(solver.iteration_number))
               for spin in solver.spin_block_names)
    print(f"\nMaximum change of Sigma(iw) from the last DMFT iteration: {diff:.3e}")

    # the same order as in seedname_sigma_iw.npz
    sigma_w = [Sigma_w[spin].data for Sigma_w in Sigma_w_sh for spin in solver.spin_block_names]
    return {f"data{i}": data for i, data in enumerate(sigma_w)}
