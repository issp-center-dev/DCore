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
# along with this program.  If not, see <https://www.gnu.org/li/show_fitcenses/>.
#

import builtins
import sys
import re
from itertools import combinations

import numpy as np

# numpy.trapz was removed in NumPy 2.4; numpy.trapezoid is available from NumPy 2.0
_trapezoid = getattr(np, "trapezoid", None) or np.trapz
import cvxpy as cp
from scipy.interpolate import interp1d
from scipy.sparse.linalg import svds

from dcore._dispatcher import MeshImFreq, GfImFreq, GfReFreq
from dcore.program_options import create_parser, parse_parameters


def __gettype(name):
    t = getattr(builtins, name)
    if isinstance(t, type):
        return t
    raise ValueError(name)


class CPSolverError(Exception):
    def __init__(self, status):
        self.status = status


def set_default_values(dictionary, default_values_dict):
    for key, value in default_values_dict.items():
        if key not in dictionary:
            dictionary[key] = value
    return dictionary


def _find_sum_rule_const(matsubara_frequencies, gf_wn, ntail, show_fit=False):
    wntail = matsubara_frequencies[-ntail:]
    gftail = gf_wn[-ntail:]
    const_imagpart = -np.mean(np.imag(gftail) * wntail)
    const_realpart = np.mean(np.real(gftail))
    if show_fit:
        import matplotlib.pyplot as plt

        z = np.linspace(wntail[0], wntail[-1], num=1000)
        plt.scatter(wntail, np.imag(gftail), zorder=5, color="C0", label="data")
        plt.plot(z, -const_imagpart / z, zorder=10, color="C1", label="fit")
        plt.xlabel(r"$\omega_n$")
        plt.ylabel(r"Im $G( \omega_n )$")
        plt.legend()
        plt.tight_layout()
        plt.show()
    return const_realpart, const_imagpart


def _find_tail_coefficients(
    matsubara_frequencies, gf_wn, ntail, tail_order, show_fit=False
):
    """Coefficients c_k of the tail, sum_{k=0}^{3} c_k / (i omega_n)^k. Those above tail_order are zero."""
    if tail_order not in (1, 2, 3):
        raise ValueError("tail_order must be 1, 2 or 3.")
    coeffs = np.zeros(4)
    coeffs[0], coeffs[1] = _find_sum_rule_const(
        matsubara_frequencies, gf_wn, ntail, show_fit=show_fit
    )
    wmax = matsubara_frequencies[-1]
    x = wmax / matsubara_frequencies[-ntail:]
    gftail = gf_wn[-ntail:]
    if tail_order >= 2:
        fit = np.linalg.lstsq(
            np.stack([np.ones_like(x), -(x**2)], axis=1), np.real(gftail), rcond=None
        )[0]
        coeffs[0], coeffs[2] = fit[0], fit[1] * wmax**2
    if tail_order >= 3:
        fit = np.linalg.lstsq(
            np.stack([-x, x**3], axis=1), np.imag(gftail), rcond=None
        )[0]
        coeffs[1], coeffs[3] = fit[0] * wmax, fit[1] * wmax**3
    return coeffs


def _calc_gf_tau(
    matsubara_frequencies,
    gf_wn,
    beta,
    const_real_tail,
    const_imag_tail,
    ntau,
    coeff2=0.0,
    coeff3=0.0,
):
    tau_grid = np.linspace(0, beta, num=ntau)
    gf_tau = -0.5 * const_imag_tail * np.ones(tau_grid.shape, dtype=np.float64)
    # Fourier transform of coeff2 / (i omega_n)^2 + coeff3 / (i omega_n)^3
    gf_tau += coeff2 * (2 * tau_grid - beta) / 4
    gf_tau += coeff3 * tau_grid * (beta - tau_grid) / 4
    kernel = lambda tau: np.sum(
        (
            np.real(gf_wn)
            - const_real_tail
            + coeff2 / matsubara_frequencies**2
        )
        * np.cos(matsubara_frequencies * tau)
        + (
            np.imag(gf_wn)
            + const_imag_tail / matsubara_frequencies
            - coeff3 / matsubara_frequencies**3
        )
        * np.sin(matsubara_frequencies * tau)
    )
    gf_tau += 2 / beta * np.vectorize(kernel)(tau_grid)
    gf_tau *= -1
    return tau_grid, gf_tau


def calc_gf_tau_from_gf_matsubara(
    matsubara_frequencies, gf_wn, ntau, ntail, beta, show_fit=False, tail_order=1
):
    const_real_tail, const_imag_tail, coeff2, coeff3 = _find_tail_coefficients(
        matsubara_frequencies, gf_wn, ntail, tail_order, show_fit=show_fit
    )
    print("Determined tail constants: {}, {}".format(const_real_tail, const_imag_tail))
    tau_grid, gf_tau = _calc_gf_tau(
        matsubara_frequencies,
        gf_wn,
        beta,
        const_real_tail,
        const_imag_tail,
        ntau,
        coeff2,
        coeff3,
    )
    return tau_grid, gf_tau, const_real_tail, const_imag_tail


def get_single_continuation(
    tau_grid,
    gf_tau,
    nsv,
    beta,
    emin,
    emax,
    num_energies,
    sum_rule_const,
    lambd,
    verbose=True,
    solver="",
    solver_opts={},
    positivity="basis",
):
    U, S, Vt, delta_energy, energies_extract = _get_svd_for_continuation(
        tau_grid, nsv, beta, emin, emax, num_energies
    )
    rho, gf_tau_fit, chi2 = _solveProblem(
        delta_energy,
        U,
        S,
        Vt,
        gf_tau,
        sum_rule_const,
        lambd,
        verbose=verbose,
        solver=solver,
        solver_opts=solver_opts,
        positivity=positivity,
    )
    rho_integrated = _trapezoid(y=rho, x=energies_extract)
    return rho, gf_tau_fit, energies_extract, rho_integrated, chi2


def get_multiple_continuations(
    tau_grid,
    gf_tau,
    nsv,
    beta,
    emin,
    emax,
    num_energies,
    sum_rule_const,
    lambdas,
    verbose=True,
    solver="",
    solver_opts={},
    positivity="basis",
):
    U, S, Vt, delta_energy, energies_extract = _get_svd_for_continuation(
        tau_grid, nsv, beta, emin, emax, num_energies
    )
    continued_densities = []
    chi2_values = []
    rho_values = []
    for lambd in lambdas:
        rho, _, chi2 = _solveProblem(
            delta_energy,
            U,
            S,
            Vt,
            gf_tau,
            sum_rule_const,
            lambd,
            verbose=verbose,
            solver=solver,
            solver_opts=solver_opts,
            positivity=positivity,
        )
        rho_integrated = _trapezoid(y=rho, x=energies_extract)
        continued_densities.append(rho)
        chi2_values.append(chi2)
        rho_values.append(rho_integrated)
    return energies_extract, continued_densities, chi2_values, rho_values


def _get_kernel_matrix(
    energies, tau_grid, beta, delta_energy, z_critical=20
):  # with z_critical=20 error of asymptote is below 1e-10
    assert tau_grid[0] == 0
    assert tau_grid[-1] == beta
    i_lc = np.searchsorted(energies, -z_critical / beta)
    i_rc = np.searchsorted(energies, +z_critical / beta)
    kernel = np.zeros((len(tau_grid), len(energies)))
    kernel[:, i_lc : i_rc + 1] = (
        0.5
        * np.exp(np.multiply.outer(0.5 * beta - tau_grid, energies[i_lc : i_rc + 1]))
        / np.cosh(0.5 * beta * energies[i_lc : i_rc + 1])
    )
    if i_lc > 0:  # asymptote for kernel for w -> -inf
        kernel[:, 0:i_lc] = np.exp(np.multiply.outer(beta - tau_grid, energies[0:i_lc]))
    if i_rc < len(energies) - 1:  # asymptote for kernel for w -> +inf
        kernel[:, i_rc + 1 : len(energies)] = np.exp(
            np.multiply.outer(-tau_grid, energies[i_rc + 1 : len(energies)])
        )
    kernel[:, 0] *= 0.5
    kernel[:, -1] *= 0.5
    kernel *= delta_energy
    return kernel


def _getSVD(matrix, nsv=None):
    if nsv == None or nsv >= min(matrix.shape) or nsv <= 0:
        raise Exception(
            "nsv must be 0 < nsv < {} (min(matrix.shape))".format(min(matrix.shape))
        )
    U, S, V = svds(matrix, k=nsv, which="LM")
    S = np.flip(S, axis=0)
    U = np.flip(U, axis=1)
    Vt = np.flip(V, axis=0)
    return U, S, Vt


def _solveProblem(
    delta_energy,
    U,
    S,
    Vt,
    gf_tau,
    sum_rule_const,
    lambd,
    verbose=True,
    solver="",
    solver_opts={},
    positivity="basis",
):
    """Returns the spectral function on the energy grid, the fit to gf_tau and chi2.

    positivity: where the non-negativity of the spectral function is imposed.
        "basis": on the expansion in the retained singular vectors, Vt.T @ rho_prime.
            The spectral function is a combination of these vectors, which makes it smooth.
        "grid": on the spectral function at each energy, of which rho_prime is the projection.
            Isolated levels can be represented. The components that are not retained
            are restricted only by the non-negativity and the sum rule.
    """
    rho_prime = cp.Variable(len(S))
    if positivity == "basis":
        errTerm = gf_tau - U @ np.diag(S) @ rho_prime
        chi2_term = 0.5 * cp.norm2(errTerm) ** 2
        V_mod = np.copy(Vt.T)
        V_mod[0, :] *= 0.5
        V_mod[-1, :] *= 0.5
        rho = Vt.T @ rho_prime
        constraints = [
            rho >= 0,
            cp.sum(delta_energy * V_mod @ rho_prime) == sum_rule_const,
        ]  # uniform real energy grid is assumed here
    elif positivity == "grid":
        # The part of gf_tau orthogonal to U does not depend on rho_prime
        errTerm = U.T @ gf_tau - cp.multiply(S, rho_prime)
        chi2_term = 0.5 * cp.sum_squares(errTerm)
        rho = cp.Variable(Vt.shape[1], nonneg=True)
        weights = np.full(Vt.shape[1], delta_energy)
        weights[[0, -1]] *= 0.5  # uniform real energy grid is assumed here
        constraints = [rho_prime == Vt @ rho, weights @ rho == sum_rule_const]
    else:
        raise ValueError(f"positivity must be basis or grid, but {positivity} is given.")
    objective = cp.Minimize(chi2_term + lambd * cp.norm1(rho_prime))

    prob = cp.Problem(objective, constraints)
    if solver == "" and positivity == "grid" and "CLARABEL" in cp.installed_solvers():
        # cvxpy would choose OSQP, whose tolerance affects the result for small lambda
        solver = "CLARABEL"
    if solver == "":
        prob.solve(verbose=verbose, **solver_opts)
    else:
        prob.solve(verbose=verbose, solver=solver, **solver_opts)
    if not prob.status.startswith("optimal"):
        raise CPSolverError(prob.status)
    gf_tau_fit = np.dot(U, S * rho_prime.value)
    chi2 = 0.5 * np.linalg.norm(gf_tau - gf_tau_fit, ord=2) ** 2
    return rho.value, gf_tau_fit, chi2


def _get_svd_for_continuation(tau_grid, nsv, beta, emin, emax, num_energies):
    energies_extract = np.linspace(emin, emax, num=num_energies)
    delta_energy = energies_extract[1] - energies_extract[0]
    kernel = _get_kernel_matrix(energies_extract, tau_grid, beta, delta_energy)
    U, S, Vt = _getSVD(kernel, nsv=nsv)
    return U, S, Vt, delta_energy, energies_extract


def _integral_kramers_kronig(
    energies_imagpart, energy_realpart, gf_imag_interp, energy_threshold
):
    enum1 = gf_imag_interp(energies_imagpart) - gf_imag_interp(energy_realpart)
    enum2 = np.gradient(gf_imag_interp(energies_imagpart), energies_imagpart)
    den = energies_imagpart - energy_realpart
    mask = np.where(np.abs(den) < energy_threshold, 1, 0)  # 1 if den is below threshold
    # avoid divide by zero with mask * energy_threshold, in this case (1 - mask == 0)
    term1 = enum1 / (den + mask * energy_threshold) * (1 - mask)
    term2 = enum2 * mask
    kernel = term1 + term2
    integral = _trapezoid(y=kernel, x=energies_imagpart)
    return integral


def get_kramers_kronig_realpart(
    energies, gf_imag, energy_threshold=1e-10, dos_threshold=1e-5
):
    if np.abs(gf_imag[0]) > dos_threshold:
        print("Warning! DOS at left interval end exceeds {}.".format(dos_threshold))
    if np.abs(gf_imag[-1]) > dos_threshold:
        print("Warning! DOS at right interval end exceeds {}.".format(dos_threshold))
    gf_real = np.zeros(energies.shape, dtype=np.float64)
    gf_imag_interp = interp1d(
        energies, gf_imag, kind="linear", bounds_error=False, fill_value=0.0
    )
    energies_noend = energies[1:-1]
    a, b = energies[0], energies[-1]
    gf_real[1:-1] = (
        gf_imag_interp(energies_noend)
        / np.pi
        * np.log((b - energies_noend) / (energies_noend - a))
    )  # assume zero DOS at endpoints
    integral_func = lambda y: _integral_kramers_kronig(
        energies, y, gf_imag_interp, energy_threshold
    )
    gf_real += np.vectorize(integral_func)(energies) / np.pi
    return energies, gf_real, gf_imag


def dos_to_gf_imag(dos):
    return -np.pi * dos


def check_parameters(params):
    n_tau = params["n_tau"]
    if n_tau <= 0:
        sys.exit("n_tau must be positive.")
    pass


def parameters_from_ini(inifile):
    parser = create_parser(["post.anacont.spm", "post.anacont.spm.solver"])
    parser.read(inifile)
    params = parser.as_dict()
    parse_parameters(params)
    solver_dict = {}
    if "post.anacont.spm.solver" in params:
        r = re.compile("^(.*)\{(.*)\}$")
        for k, v in params["post.anacont.spm.solver"].items():
            try:
                m = r.search(k)
                if m is None:
                    continue

                param_name, param_type_str = m.group(1), m.group(2)
                param_type = __gettype(param_type_str)
            except RuntimeError:
                raise RuntimeError("Unknown type or unrecognized format : " + k)
            solver_dict[param_name] = param_type(v)
    params["post.anacont.spm.solver"] = solver_dict
    return params


def anacont(sigma_iw_npz, beta, mesh_w, params_spm, params_spm_solver):

    n_tau = params_spm["n_tau"]
    if n_tau <= 0:
        print(
            f"Negative value of n_tau is given ({n_tau}), so n_tau will be determined from the size of sigma_iw"
        )
        n_tau = sigma_iw_npz["data0"].shape[0] // 2
    print(f"n_tau = {n_tau}")
    n_tail = params_spm["n_tail"]
    tail_order = params_spm.get("tail_order", 1)
    show_fit = params_spm["show_fit"]

    n_sv = params_spm["n_sv"]
    L1_coeff = params_spm["lambda"]
    solver = params_spm["solver"]
    verbose_opt = params_spm["verbose_opt"]
    positivity = params_spm.get("positivity", "basis")

    data_w = {}
    num_data = np.sum([key.startswith("data") for key in sigma_iw_npz.keys()])
    for idata in range(num_data):
        key = f"data{idata}"
        data = sigma_iw_npz[key]
        n_matsubara = data.shape[0] // 2
        n_matsubara_retain = min(n_matsubara, params_spm["n_matsubara"])
        mesh_iw = MeshImFreq(beta, "Fermion", n_matsubara_retain)
        gf_iw = GfImFreq(data=data, beta=beta, mesh=mesh_iw)
        n_orbitals = gf_iw.data.shape[1]
        iws = list(gf_iw.mesh.values())
        ws = list(mesh_w.values())
        matsubara_frequencies = np.imag(iws[n_matsubara_retain:])
        sigma_w_data = np.zeros((len(ws), n_orbitals, n_orbitals), dtype=np.complex128)

        def _continue(gf_wn, i_orb, j_orb, basis=""):
            # gf_wn(-iw) = gf_wn(iw)^*, namely, the spectral function is real
            print(
                f"Performing analytic continuation for data index {idata} and orbital indices {i_orb}, {j_orb}{basis}..."
            )

            tau_grid, gf_tau, const_real_tail, const_imag_tail = (
                calc_gf_tau_from_gf_matsubara(
                    matsubara_frequencies,
                    gf_wn,
                    n_tau,
                    n_tail,
                    beta,
                    show_fit=show_fit,
                    tail_order=tail_order,
                )
            )
            if basis and const_imag_tail <= 0:
                # One of the bases may have no spectral weight. Noise can then make the weight negative.
                print(f"The spectral weight {const_imag_tail:.3e} in this basis is not positive. The spectral function in this basis is set to zero.")
                return np.full(len(ws), const_real_tail, dtype=np.complex128)

            try:
                density, gf_tau_fit, energies_extract, sum_rule_const, chi2 = (
                    get_single_continuation(
                        tau_grid,
                        gf_tau,
                        n_sv,
                        beta,
                        ws[0],
                        ws[-1],
                        len(ws),
                        sum_rule_const=const_imag_tail,
                        lambd=L1_coeff,
                        verbose=verbose_opt,
                        solver=solver,
                        solver_opts=params_spm_solver,
                        positivity=positivity,
                    )
                )
            except CPSolverError as e:
                print(f'ERROR: Optimization problem in spm anacont of sigma_iw["data{idata}"][{i_orb}, {j_orb}]{basis} is {e.status} and cannot be solved.')
                sys.exit(1)

            energies, gf_real, gf_imag = get_kramers_kronig_realpart(
                energies_extract, dos_to_gf_imag(density)
            )
            gf_real += const_real_tail

            if params_spm.get("show_result", False):
                import matplotlib.pyplot as plt

                plt.axhline(y=0, xmin=energies[0], xmax=energies[-1], color="lightgrey")
                plt.plot(energies, gf_real, label=r"Re $G( \omega )$")
                plt.plot(energies, gf_imag, label=r"Im $G( \omega )$")
                plt.xlim(energies[0], energies[-1])
                plt.xlabel(r"$\omega$")
                plt.legend()
                plt.tight_layout()
                plt.show()
                plt.close()
            return gf_real + 1j * gf_imag

        gf_wn = gf_iw.data[n_matsubara : n_matsubara + n_matsubara_retain]
        for i_orb in range(n_orbitals):
            sigma_w_data[:, i_orb, i_orb] = _continue(gf_wn[:, i_orb, i_orb], i_orb, i_orb)
        # The off-diagonal elements A_ij of the spectral function have either sign or are complex. The non-negativity holds
        # for the diagonal elements in the bases (|i> +- |j>)/sqrt(2) and (|i> +- i|j>)/sqrt(2), which are
        # (A_ii + A_jj)/2 +- Re A_ij and (A_ii + A_jj)/2 -+ Im A_ij, respectively.
        for i_orb, j_orb in combinations(range(n_orbitals), 2):
            gf_ij, gf_ji = gf_wn[:, i_orb, j_orb], gf_wn[:, j_orb, i_orb]
            average = (gf_wn[:, i_orb, i_orb] + gf_wn[:, j_orb, j_orb]) / 2
            parts = []
            for part, factor in (((gf_ij + gf_ji) / 2, ""), ((gf_ij - gf_ji) / 2j, "i")):
                if np.any(part):
                    # The second part is (A_ii + A_jj)/2 + Im A_ij in the basis |i> - i|j>
                    plus, minus = [
                        _continue(average + sign * part, i_orb, j_orb, f" (basis |{i_orb}> {pm} {factor}|{j_orb}>)")
                        for sign, pm in ((1, "-" if factor else "+"), (-1, "+" if factor else "-"))
                    ]
                    parts.append((plus - minus) / 2)
                else:
                    parts.append(np.zeros(len(ws), dtype=np.complex128))
            sigma_w_data[:, i_orb, j_orb] = parts[0] + 1j * parts[1]
            sigma_w_data[:, j_orb, i_orb] = parts[0] - 1j * parts[1]
        sigma_w = GfReFreq(mesh=mesh_w, data=sigma_w_data)
        data_w[key] = sigma_w.data
    return data_w
