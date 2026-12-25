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
import sys

from dcore.dmft_core import DMFTCoreSolver
from dcore.impurity_solvers import solver_classes
from dcore.program_options import create_parser, parse_parameters


def anacont(inifile, mesh_w, num_processes=1):
    """
    Solve the impurity models once more, starting from the results of the last DMFT iteration,
    and return the self-energy on omega + i*eta. The results of dcore are not changed.
    """
    parser = create_parser(["model", "system", "impurity_solver", "mpi", "post.anacont.impurity_solver"])
    parser.read(inifile)
    params = parser.as_dict()
    parse_parameters(params)

    solver_name = params["impurity_solver"]["name"]
    if not solver_classes[solver_name].is_gf_realomega_available():
        sys.exit(f"ERROR: impurity solver {solver_name} does not calculate real-frequency quantities.")

    params["impurity_solver"]["eta{float}"] = params["post.anacont.impurity_solver"]["eta"]
    params["mpi"]["num_processes"] = num_processes

    solver = DMFTCoreSolver(params["model"]["seedname"], params, read_only=True, restart=True)
    Gloc_iw_sh, _, _ = solver.calc_Gloc()
    omega = list(mesh_w.values())
    mesh = (omega[0], omega[-1], len(omega))
    _, _, Sigma_w_sh = solver.solve_impurity_models(Gloc_iw_sh, "_real_frequency", mesh=mesh)

    # the same order as in seedname_sigma_iw.npz
    sigma_w = [Sigma_w[spin].data for Sigma_w in Sigma_w_sh for spin in solver.spin_block_names]
    return {f"data{i}": data for i, data in enumerate(sigma_w)}
