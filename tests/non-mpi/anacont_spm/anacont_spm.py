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

import numpy as np

# numpy.trapz was removed in NumPy 2.4; numpy.trapezoid is available from NumPy 2.0
_trapezoid = getattr(np, "trapezoid", None) or np.trapz
from scipy.stats import norm

def _get_matsubara_frequencies_fermionic(n_matsubara, beta):
    return np.pi / beta * (2 * np.arange(0, n_matsubara, 1) + 1)

def _calc_gf_matsubara(energies_dos, dos, beta, n_matsubara):
    matsubara_freq = _get_matsubara_frequencies_fermionic(n_matsubara, beta)
    integrate = lambda wn : _trapezoid(y=dos / (1.0j * wn - energies_dos), x=energies_dos)
    gf_matsubara = np.vectorize(integrate)(matsubara_freq)
    return matsubara_freq, gf_matsubara

def _get_dos_semicircular(energies, r):
    return 2.0 / np.pi / r * np.sqrt(np.maximum(1 - np.square(energies / r), 0))

def test_find_sum_rule_const():
    from dcore.anacont.spm import _find_sum_rule_const
    a = 1.123
    b = 2.234
    beta = 40
    n_matsubara = 1000
    n_matsubara_tail = 100
    wn = _get_matsubara_frequencies_fermionic(n_matsubara, beta)
    gf_wn = a - 1j * b / wn
    a_test, b_test = _find_sum_rule_const(wn, gf_wn, n_matsubara_tail, False)
    assert np.allclose(a_test, a, atol=1e-9)
    assert np.allclose(b_test, b, atol=1e-9)

def test_calc_gf_tau_trivial():
    from dcore.anacont.spm import _calc_gf_tau
    a = 1.123
    b = 2.234
    beta = 40
    n_matsubara = 1000
    ntau = 4
    wn = _get_matsubara_frequencies_fermionic(n_matsubara, beta)
    gf_wn = gf_wn = a - 1j * b / wn
    tau_grid, gf_tau = _calc_gf_tau(wn, gf_wn, beta, a, b, ntau)
    tau_grid_expected = np.linspace(0, beta, num=ntau)
    assert np.allclose(tau_grid, tau_grid_expected, atol=1e-10)
    gf_tau_expected = 0.5 * b * np.ones(ntau, dtype=np.float64)
    assert np.allclose(gf_tau, gf_tau_expected, atol=1e-10)

def test_calc_gf_tau_nontrivial():
    from dcore.anacont.spm import _calc_gf_tau, _find_sum_rule_const
    beta = 40
    n_matsubara = 1000
    n_matsubara_tail = 100

    energies_real = np.linspace(-5, 5, num=1000)
    dos = _get_dos_semicircular(energies_real, 4)
    dos_integrated = _trapezoid(dos, energies_real)
    assert np.allclose(dos_integrated, 1, atol=1e-13)

    ntau = 11
    wn = _get_matsubara_frequencies_fermionic(n_matsubara, beta)
    _, gf_wn = _calc_gf_matsubara(energies_real, dos, beta, n_matsubara)
    a = 1.123
    gf_wn += a

    a_test, b_test = _find_sum_rule_const(wn, gf_wn, n_matsubara_tail, False)
    assert np.allclose(a_test, a, atol=1e-4)
    assert np.allclose(b_test, 1, atol=1e-3)

    tau_grid, gf_tau = _calc_gf_tau(wn, gf_wn, beta, a_test, b_test, ntau)
    tau_grid_expected = np.linspace(0, beta, num=ntau)
    assert np.allclose(tau_grid, tau_grid_expected, atol=1e-10)
    gf_tau_expected = np.array([0.49991359, 0.04029338, 0.02124658, 0.01544472, 0.0131402, 0.01249759, 0.0131402, 0.01544472, 0.02124658, 0.04029338, 0.49991359])
    assert np.allclose(gf_tau, gf_tau_expected, atol=1e-10)

def test_calc_gf_tau_from_gf_matsubara():
    from dcore.anacont.spm import calc_gf_tau_from_gf_matsubara
    ntau = 11
    n_matsubara = 1000
    n_matsubara_tail = 100
    beta = 40

    energies_real = np.linspace(-5, 5, num=1000)
    dos = _get_dos_semicircular(energies_real, 4)
    dos_integrated = _trapezoid(dos, energies_real)
    assert np.allclose(dos_integrated, 1, atol=1e-13)

    ntau = 11
    matsubara_freq, gf_wn = _calc_gf_matsubara(energies_real, dos, beta, n_matsubara)

    tau_grid, gf_tau, const_real_tail, const_imag_tail = calc_gf_tau_from_gf_matsubara(matsubara_freq, gf_wn, ntau, n_matsubara_tail, beta, False)

    tau_grid_expected = np.linspace(0, beta, num=ntau)
    assert np.allclose(const_real_tail, 0, atol=1e-10)
    assert np.allclose(const_imag_tail, 1.0, atol=1e-3)
    assert np.allclose(tau_grid, tau_grid_expected, atol=1e-10)
    gf_tau_expected = np.array([0.49991359, 0.04029338, 0.02124658, 0.01544472, 0.0131402, 0.01249759, 0.0131402, 0.01544472, 0.02124658, 0.04029338, 0.49991359])
    assert np.allclose(gf_tau, gf_tau_expected, atol=1e-10)

def test_get_kernel_matrix():
    from dcore.anacont.spm import _get_kernel_matrix
    beta = 40
    energies = np.linspace(-3, 3, num=5)
    delta_energy = energies[1] - energies[0]
    tau_grid = np.linspace(0, beta, num=3)
    kernel = _get_kernel_matrix(energies, tau_grid, beta, delta_energy)
    kernel_expected = np.array([[5.75073606e-53, 1.31347661e-26, 7.50000000e-01, 1.50000000e+00, 7.50000000e-01], [6.56738307e-27, 1.40364345e-13, 7.50000000e-01, 1.40364345e-13, 6.56738307e-27], [7.50000000e-01, 1.50000000e+00, 7.50000000e-01, 1.31347661e-26, 5.75073606e-53]])
    assert np.allclose(kernel, kernel_expected, atol=1e-10)

def test_get_kernel_matrix_extreme_energies():
    from dcore.anacont.spm import _get_kernel_matrix
    beta = 40
    energies = np.linspace(-30, 30, num=5)
    delta_energy = energies[1] - energies[0]
    tau_grid = np.linspace(0, beta, num=3)
    kernel = _get_kernel_matrix(energies, tau_grid, beta, delta_energy)
    kernel_expected = np.array([
        [0.00000000e+000, 3.97559483e-260, 7.50000000e+000, 1.50000000e+001, 7.50000000e+000], 
        [1.98779741e-260, 7.72230033e-130, 7.50000000e+000, 7.72230033e-130, 1.98779741e-260], 
        [7.50000000e+000, 1.50000000e+001, 7.50000000e+000, 3.97559483e-260, 0.00000000e+000]])
    assert np.allclose(kernel, kernel_expected, atol=1e-10)

def test_getSVD():
    from dcore.anacont.spm import _getSVD, _get_kernel_matrix
    beta = 40
    nsv = 2
    ntau = 3
    nenergies = 5
    energies = np.linspace(-3, 3, num=nenergies)
    delta_energy = energies[1] - energies[0]
    tau_grid = np.linspace(0, beta, num=ntau)
    kernel = _get_kernel_matrix(energies, tau_grid, beta, delta_energy)
    U, S, Vt = _getSVD(kernel, nsv=nsv)
    S_expected = np.array([2.02869452, 1.67705098])
    assert np.allclose(S, S_expected, atol=1e-7)
    assert U.shape == (ntau, nsv)
    assert Vt.shape == (nsv, nenergies)

def test_get_svd_for_continuation():
    from dcore.anacont.spm import _get_svd_for_continuation
    beta = 40
    nsv = 2
    ntau = 5
    num_energies = 6

    emin = -4
    emax = 6
    tau_grid = np.linspace(0, beta, num=ntau)

    U, S, Vt, delta_energy, energies_extract = _get_svd_for_continuation(tau_grid, nsv, beta, emin, emax, num_energies)

    energies_extract_expected = np.linspace(emin, emax, num_energies)
    S_expected = np.array([3.28875483, 2.48129071])
    assert np.allclose(S, S_expected, atol=1e-7)
    assert U.shape == (ntau, nsv)
    assert Vt.shape == (nsv, num_energies)
    assert np.allclose(delta_energy, (emax - emin) / (num_energies - 1), atol=1e-7)
    assert np.allclose(energies_extract, energies_extract_expected, atol=1e-7)

def test_solveProblem():
    from dcore.anacont.spm import _solveProblem, _find_sum_rule_const, _calc_gf_tau, _get_svd_for_continuation
    beta = 40
    nsv = 100
    n_matsubara = 1000
    n_matsubara_tail = 100
    lambd = 1e-5
    ntau = 1000

    emin = -6
    emax = 6
    num_energies = 1000
    energies = np.linspace(emin, emax, num=num_energies)
    dos = 0.4 * norm.pdf(energies, loc=0.0, scale=0.15)
    dos += 0.3 * norm.pdf(energies, loc=-1.0, scale=0.4)
    dos += 0.3 * norm.pdf(energies, loc=+1.0, scale=0.4)

    wn, gf_wn = _calc_gf_matsubara(energies, dos, beta, n_matsubara)
    a_test, b_test = _find_sum_rule_const(wn, gf_wn, n_matsubara_tail, False)
    tau_grid, gf_tau = _calc_gf_tau(wn, gf_wn, beta, a_test, b_test, ntau)

    U, S, Vt, delta_energy, energies_extract = _get_svd_for_continuation(tau_grid, nsv, beta, emin, emax, num_energies)

    rho, gf_tau_fit, chi2 = _solveProblem(delta_energy, U, S, Vt, gf_tau, b_test, lambd, verbose=False)

    d_bhatt = _trapezoid(y=np.sqrt(np.multiply(rho, dos)), x=energies_extract)
    assert np.allclose(d_bhatt, 1.0, atol=1e-2)
    assert np.allclose(gf_tau_fit, gf_tau, rtol=1e-3)
    assert np.allclose(chi2, 3.4763690885418575e-06, atol=1e-5)

def test_integral_kramers_kronig():
    from dcore.anacont.spm import _integral_kramers_kronig, dos_to_gf_imag
    from scipy.interpolate import interp1d

    energies = np.linspace(-5, 5, num=1000)
    dos = _get_dos_semicircular(energies, 4)
    gf_imag = dos_to_gf_imag(dos)
    ip = interp1d(energies, gf_imag, fill_value=0, assume_sorted=True)

    results = [
        _integral_kramers_kronig(energies, -3, ip, 1e-10),
        _integral_kramers_kronig(energies, -2, ip, 1e-10),
        _integral_kramers_kronig(energies,  0, ip, 1e-10),
        _integral_kramers_kronig(energies,  2, ip, 1e-10),
        _integral_kramers_kronig(energies,  3, ip, 1e-10)
    ]
    expected_results = [-0.7196181351109775, 
                        -0.4185049136590478, 
                        5.551115123125783e-17, 
                        0.41850491365904774, 
                        0.7196181351109775]
    assert np.allclose(results, expected_results, atol=1e-7)

def test_get_kramers_kronig_realpart():
    from dcore.anacont.spm import get_kramers_kronig_realpart, dos_to_gf_imag
    energies = np.linspace(-5, 5, num=10)
    dos = _get_dos_semicircular(energies, 4)
    gf_imag = dos_to_gf_imag(dos)

    energies_result, gf_real_result, gf_imag_result = get_kramers_kronig_realpart(energies, gf_imag)
    assert np.allclose(energies_result, energies, atol=1e-7)
    assert np.allclose(gf_imag_result, gf_imag, atol=1e-7)
    gf_real_expected = [-0.27741992, -0.38657675, -0.35563321, -0.20813572, -0.06925385, 0.06925385, 0.20813572, 0.35563321, 0.38657675, 0.27741992]
    assert np.allclose(gf_real_result, gf_real_expected, atol=1e-7)

def test_get_single_continuation():
    from dcore.anacont.spm import get_single_continuation, calc_gf_tau_from_gf_matsubara, calc_gf_tau_from_gf_matsubara
    beta = 40
    nsv = 24
    emin = -10
    emax = +10
    num_energies = 100
    lambd = 1e-5
    n_matsubara = 1000
    n_matsubara_tail = 100
    ntau = 25

    energies_dos = np.linspace(-5, 5, num=1000)
    dos = _get_dos_semicircular(energies_dos, 4)
    dos_integrated = _trapezoid(dos, energies_dos)
    assert np.allclose(dos_integrated, 1, atol=1e-13)

    matsubara_freq, gf_wn = _calc_gf_matsubara(energies_dos, dos, beta, n_matsubara)

    tau_grid, gf_tau, const_real_tail, const_imag_tail = calc_gf_tau_from_gf_matsubara(matsubara_freq, gf_wn, ntau, n_matsubara_tail, beta, False)

    rho, gf_tau_fit, energies_extract, rho_integrated, chi2 = get_single_continuation(tau_grid, gf_tau, nsv, beta, emin, emax, num_energies, const_imag_tail, lambd, verbose=False)

    assert np.allclose(energies_extract, np.linspace(emin, emax, num=num_energies), atol=1e-7)
    gf_tau_expected = [0.49991358,0.09333313,0.04778339,0.03272457,0.02555529,0.02121236,0.01818985,0.01594869,0.01426303,0.01302357,0.01217094,0.01167125,0.01150657,0.01167125,0.01217094,0.01302357,0.01426303,0.01594869,0.01818985,0.02121236,0.0255553,0.03272457,0.04778339,0.09333313,0.4999136]
    assert np.allclose(gf_tau_fit, gf_tau_expected, atol=1e-7)
    rho_expected = [1.07775066e-02, 2.15550441e-02, 2.15550870e-02, 2.15551471e-02, 2.15552316e-02, 2.15553497e-02, 2.15555150e-02, 2.15557466e-02, 2.15560709e-02, 2.15565250e-02, 2.15571609e-02, 2.15580514e-02, 2.15592984e-02, 2.15610444e-02, 2.15634895e-02, 2.15669134e-02, 2.15717080e-02, 2.15784219e-02, 2.15878231e-02, 2.16009876e-02, 2.16194217e-02, 2.16452342e-02, 2.16813780e-02, 2.17319868e-02, 2.18028475e-02, 2.19020594e-02, 2.20409578e-02, 2.22354006e-02, 2.25075661e-02, 2.28884565e-02, 2.34213769e-02, 2.41667567e-02, 2.52088009e-02, 2.66646059e-02, 2.86965353e-02, 3.15287768e-02, 3.54689939e-02, 4.09355828e-02, 4.84896786e-02, 5.88674767e-02, 7.29997831e-02, 9.19856400e-02, 1.16940499e-01, 1.48531250e-01, 1.85753022e-01, 2.22880063e-01, 2.42065567e-01, 1.96807911e-01, 1.14185563e-09, 2.18439045e-01, 2.18439043e-01, 1.05573341e-09, 1.96807909e-01, 2.42065565e-01, 2.22880061e-01, 1.85753020e-01, 1.48531248e-01, 1.16940497e-01, 9.19856382e-02, 7.29997814e-02, 5.88674750e-02, 4.84896769e-02, 4.09355810e-02, 3.54689923e-02, 3.15287750e-02, 2.86965336e-02, 2.66646041e-02, 2.52087992e-02, 2.41667550e-02, 2.34213750e-02, 2.28884548e-02, 2.25075642e-02, 2.22353988e-02, 2.20409560e-02, 2.19020576e-02, 2.18028457e-02, 2.17319849e-02, 2.16813762e-02, 2.16452325e-02, 2.16194200e-02, 2.16009858e-02, 2.15878213e-02, 2.15784200e-02, 2.15717062e-02, 2.15669117e-02, 2.15634878e-02, 2.15610426e-02, 2.15592965e-02, 2.15580496e-02, 2.15571593e-02, 2.15565232e-02, 2.15560691e-02, 2.15557448e-02, 2.15555132e-02, 2.15553478e-02, 2.15552298e-02, 2.15551454e-02, 2.15550851e-02, 2.15550421e-02, 1.07775057e-02]
    assert np.allclose(rho, rho_expected, atol=1e-3)
    assert np.allclose(rho_integrated, const_imag_tail, atol=1e-3)
    assert np.allclose(chi2, 3.4611947346021525e-06, atol=1e-6)


def test_get_multiple_continuations():
    from dcore.anacont.spm import get_multiple_continuations, calc_gf_tau_from_gf_matsubara, calc_gf_tau_from_gf_matsubara
    beta = 40
    nsv = 24
    emin = -10
    emax = +10
    num_energies = 100
    lambdas = np.logspace(-10, 3, num=3)
    n_matsubara = 1000
    n_matsubara_tail = 100
    ntau = 25

    energies_dos = np.linspace(-5, 5, num=1000)
    dos = _get_dos_semicircular(energies_dos, 4)
    dos_integrated = _trapezoid(dos, energies_dos)
    assert np.allclose(dos_integrated, 1, atol=1e-13)

    matsubara_freq, gf_wn = _calc_gf_matsubara(energies_dos, dos, beta, n_matsubara)

    tau_grid, gf_tau, const_real_tail, const_imag_tail = calc_gf_tau_from_gf_matsubara(matsubara_freq, gf_wn, ntau, n_matsubara_tail, beta, False)

    energies_extract, continued_densities, chi2_values, rho_values = get_multiple_continuations(tau_grid, gf_tau, nsv, beta, emin, emax, num_energies, const_imag_tail, lambdas, verbose=False)

    assert np.allclose(energies_extract, np.linspace(emin, emax, num=num_energies), atol=1e-7)
    chi2_expected = [2.4602174332077003e-06, 7.553104010527706e-05, 0.006548520565913404]
    assert np.allclose(chi2_values, chi2_expected, atol=1e-7)
    assert np.allclose(rho_values, const_imag_tail * np.ones(len(rho_values)), atol=1e-7)
    assert len(lambdas) == len(continued_densities)
    assert np.all([num_energies == len(cd) for cd in continued_densities])

def _levels_on_grid(energies, positions, weights):
    """Spectral function made of sharp levels, each on one point of the grid"""
    rho = np.zeros(len(energies))
    for position, weight in zip(positions, weights):
        rho[np.argmin(np.abs(energies - position))] += weight / (energies[1] - energies[0])
    return rho

def _continue_sharp_levels(nsv, lambd=1e-9):
    from dcore.anacont.spm import get_single_continuation, _get_kernel_matrix
    beta = 40
    emin, emax, num_energies = -4, 4, 401
    energies = np.linspace(emin, emax, num=num_energies)
    rho_exact = _levels_on_grid(energies, [-0.5, 1.0], [0.4, 0.6])
    tau_grid = np.linspace(0, beta, num=201)
    gf_tau = _get_kernel_matrix(energies, tau_grid, beta, energies[1] - energies[0]) @ rho_exact
    rho, gf_tau_fit, _, rho_integrated, _ = get_single_continuation(tau_grid, gf_tau, nsv, beta, emin, emax, num_energies, 1.0, lambd, verbose=False, positivity="grid")
    return energies, rho, gf_tau, gf_tau_fit, rho_integrated

def test_sharp_levels_are_recovered_with_positivity_on_grid():
    # The kernel is known exactly and there is no noise, so that the levels have to come out where they are.
    energies, rho, gf_tau, gf_tau_fit, rho_integrated = _continue_sharp_levels(nsv=30)
    delta_energy = energies[1] - energies[0]
    assert np.all(rho >= -1e-6)
    assert np.allclose(rho_integrated, 1.0, atol=1e-6)
    assert np.allclose(gf_tau_fit, gf_tau, atol=2e-4)
    for position, weight in [(-0.5, 0.4), (1.0, 0.6)]:
        near = np.abs(energies - position) < 0.25
        assert np.allclose(np.sum(rho[near]) * delta_energy, weight, atol=0.01)
        assert np.allclose(np.sum((rho * energies)[near]) / np.sum(rho[near]), position, atol=0.01)

def test_number_of_singular_values_is_irrelevant_with_positivity_on_grid():
    # Weight below each energy, which is not sensitive to the width of the peaks
    cumulative = []
    for nsv in (25, 40):
        energies, rho, _, _, _ = _continue_sharp_levels(nsv)
        cumulative.append(np.array([np.sum(rho[energies < e]) for e in (-0.75, -0.25, 0.25, 0.75, 1.25)]) * (energies[1] - energies[0]))
    assert np.allclose(cumulative[0], cumulative[1], atol=0.01)

def test_find_tail_coefficients():
    from dcore.anacont.spm import _find_tail_coefficients
    coefficients = [1.123, 2.234, -0.7, 3.1]
    wn = _get_matsubara_frequencies_fermionic(1000, 40)
    gf_wn = sum(c / (1j * wn) ** k for k, c in enumerate(coefficients))
    assert np.allclose(_find_tail_coefficients(wn, gf_wn, 100, 3), coefficients, atol=1e-7)
    order2 = _find_tail_coefficients(wn, gf_wn, 100, 2)
    assert np.allclose(order2[[0, 2]], [1.123, -0.7], atol=1e-7)
    assert order2[3] == 0

def test_calc_gf_tau_higher_order_tail():
    from dcore.anacont.spm import calc_gf_tau_from_gf_matsubara, _get_kernel_matrix
    beta = 40
    energies = np.linspace(-5, 5, num=1000)
    dos = _get_dos_semicircular(energies - 0.7, 4)  # asymmetric, so that the 1/w^2 term is finite
    dos /= _trapezoid(dos, energies)
    wn, gf_wn = _calc_gf_matsubara(energies, dos, beta, 1000)
    ntau = 101
    tau_grid = np.linspace(0, beta, num=ntau)
    exact = _get_kernel_matrix(energies, tau_grid, beta, energies[1] - energies[0]) @ dos

    error = {}
    for order in (1, 2, 3):
        _, gf_tau, _, const_imag_tail = calc_gf_tau_from_gf_matsubara(wn, gf_wn + 1.123, ntau, 100, beta, False, tail_order=order)
        error[order] = np.max(np.abs(gf_tau - exact))
    assert error[2] < 0.1 * error[1]
    assert error[3] < 0.2 * error[2]
    assert error[3] < 1e-5
    assert np.allclose(const_imag_tail, 1.0, atol=1e-5)

def test_anacont_uses_tail_order():
    from dcore._dispatcher import MeshReFreq
    from dcore.anacont.spm import anacont
    beta = 40
    level = 0.5
    wn = _get_matsubara_frequencies_fermionic(200, beta)
    wn = np.concatenate([-wn[::-1], wn])
    sigma = (1.5 + 1.0 / (1j * wn - level)).reshape(-1, 1, 1)
    params = {"n_matsubara": 100000, "n_tau": 201, "n_tail": 50, "n_sv": 30, "lambda": 1e-9, "solver": "", "verbose_opt": False, "show_fit": False, "positivity": "grid"}
    integrated = {}
    for order in (1, 3):
        mesh_w = MeshReFreq(-4, 4, 401)
        data = anacont({"data0": sigma}, beta, mesh_w, {**params, "tail_order": order}, {})["data0"]
        integrated[order] = np.sum(-data[:, 0, 0].imag / np.pi) * 0.02
    assert abs(integrated[3] - 1) < 0.1 * abs(integrated[1] - 1)

def test_unknown_tail_order_is_rejected():
    from dcore.anacont.spm import calc_gf_tau_from_gf_matsubara
    import pytest
    wn = _get_matsubara_frequencies_fermionic(100, 40)
    for order in (0, 4):
        with pytest.raises(ValueError):
            calc_gf_tau_from_gf_matsubara(wn, 1 / (1j * wn), 11, 10, 40, False, tail_order=order)

def test_unknown_positivity_is_rejected():
    from dcore.anacont.spm import _solveProblem
    import pytest
    U, S, Vt = np.eye(3)[:, :2], np.ones(2), np.eye(4)[:2]
    with pytest.raises(ValueError):
        _solveProblem(0.1, U, S, Vt, np.ones(3), 1.0, 1e-5, verbose=False, positivity="other")

def test_default_options_keep_previous_behavior():
    from dcore.program_options import create_parser
    parser = create_parser(["post.anacont.spm"])
    params = parser.as_dict()["post.anacont.spm"]
    assert params["positivity"] == "basis"
    assert params["tail_order"] == 1

def test_default_solver_is_accurate_with_positivity_on_grid():
    import cvxpy
    import pytest
    if "CLARABEL" not in cvxpy.installed_solvers():
        pytest.skip("CLARABEL is not installed")
    # The solution must be determined by lambda, not by the tolerance of a first-order solver.
    from dcore.anacont.spm import _solveProblem, _get_svd_for_continuation, _get_kernel_matrix
    beta, nsv = 40, 30
    tau_grid = np.linspace(0, beta, num=201)
    U, S, Vt, delta_energy, energies = _get_svd_for_continuation(tau_grid, nsv, beta, -4, 4, 401)
    gf_tau = _get_kernel_matrix(energies, tau_grid, beta, delta_energy) @ _levels_on_grid(energies, [-0.5, 1.0], [0.4, 0.6])
    gf_tau += 1e-4 * np.random.default_rng(0).normal(size=gf_tau.size)
    cumulative = []
    for solver in ("", "CLARABEL"):
        rho, _, _ = _solveProblem(delta_energy, U, S, Vt, gf_tau, 1.0, 1e-8, verbose=False, solver=solver, positivity="grid")
        cumulative.append(np.cumsum(rho) * delta_energy)
    assert np.allclose(cumulative[0], cumulative[1], atol=1e-3)

def _anacont_two_orbitals(vectors, positions, noise=0.0, constant=0.0, **params):
    """Continuation of sum_l v_l v_l^+ / (i omega_n - e_l) + constant, and the weights below and above omega = 0"""
    from dcore._dispatcher import MeshReFreq
    from dcore.anacont.spm import anacont
    beta, n = 20, 1000
    wn = _get_matsubara_frequencies_fermionic(n, beta)
    residues = [np.outer(v, np.conj(v)) for v in vectors]
    sigma = sum(r[None] / (1j * wn - e)[:, None, None] for r, e in zip(residues, positions))
    rng = np.random.default_rng(0)
    sigma = sigma + constant + noise * (rng.normal(size=sigma.shape) + 1j * rng.normal(size=sigma.shape))
    sigma = np.concatenate([sigma[::-1].conj().transpose(0, 2, 1), sigma])
    params = {"n_matsubara": n, "n_tau": -1, "n_tail": 100, "n_sv": 30, "lambda": 1e-5, "solver": "", "verbose_opt": False, "show_fit": False, **params}
    mesh_w = MeshReFreq(-4, 4, 401)
    data = anacont({"data0": sigma}, beta, mesh_w, params, {})["data0"]
    w = np.linspace(-4, 4, 401)
    spectrum = 1j * (data - data.conj().transpose(0, 2, 1)) / (2 * np.pi)
    weights = [_trapezoid(spectrum[mask], w[mask], axis=0) for mask in (w <= 0, w >= 0)]
    return data, np.array(weights), np.array(residues)

_OFFDIAGONAL_CASES = {
    "negative_weight": [(1, -0.8), (0.5, 0.8)],
    "zero_weight": [(0.7, -0.7), (0.7, 0.7)],
    "both_signs": [(1, 0.9), (0.8, -0.5)],
    "complex": [(1, 0.5j), (0.6, 0.6)],
    "three_orbitals": [(1, 0.5j, -0.4), (0.6, 0.6, 0.5)],
}

def test_offdiagonal_elements():
    # The spectral function is non-negative only as a matrix. The off-diagonal elements have either sign and may be complex.
    for name, vectors in _OFFDIAGONAL_CASES.items():
        for positivity in ("basis", "grid"):
            _, weights, exact = _anacont_two_orbitals(vectors, (-1, 1), tail_order=3, positivity=positivity)
            assert np.allclose(weights, exact, atol=0.05), (name, positivity, weights, exact)

def test_offdiagonal_real_part_and_constant():
    # Far from the levels, the continuation is close to the exact function including its Hermitian part
    vectors, positions = [(1, 0.5j), (0.6, 0.6)], (-1, 1)
    constant = np.array([[0.5, 0.3 - 0.4j], [0.3 + 0.4j, -0.2]])
    w = np.linspace(-4, 4, 401)
    far = np.abs(w) > 3
    exact = constant + sum(np.outer(v, np.conj(v)) / (w[far] - e)[:, None, None] for v, e in zip(vectors, positions))
    for positivity in ("basis", "grid"):
        for tail_order in (1, 3):
            data, _, _ = _anacont_two_orbitals(vectors, positions, constant=constant, tail_order=tail_order, positivity=positivity)
            assert np.allclose(data[far], exact, atol=0.15), (positivity, tail_order)

def test_offdiagonal_noise_does_not_stop_the_continuation():
    # The spectral function vanishes for the off-diagonal element or for one of the bases
    cases = [[(1, 0), (0, 1)], [(1, 1), (0.6, 0.6)], [(1, 1j), (0.6, 0.6j)]]
    for vectors in cases:
        for positivity in ("basis", "grid"):
            for noise in (1e-8, 1e-4):
                _, weights, exact = _anacont_two_orbitals(vectors, (-1, 1), noise=noise, tail_order=3, positivity=positivity)
                assert np.allclose(weights, exact, atol=0.05), (vectors, positivity, noise)

def test_anacont_with_parameters_of_previous_versions(monkeypatch):
    # positivity and tail_order may be missing if anacont is called directly
    from dcore.anacont import spm
    used = {}
    def record(name, key):
        original = getattr(spm, name)
        def wrapper(*args, **kwargs):
            used[key] = kwargs[key]
            return original(*args, **kwargs)
        monkeypatch.setattr(spm, name, wrapper)
    record("get_single_continuation", "positivity")
    record("calc_gf_tau_from_gf_matsubara", "tail_order")
    _, weights, exact = _anacont_two_orbitals([(1, 0), (0, 1)], (-1, 1))
    assert used == {"positivity": "basis", "tail_order": 1}
    assert np.allclose(weights, exact, atol=0.05)

def test_anacont_uses_positivity():
    # Only the constraint at each energy makes the levels sharp
    height = {}
    for positivity in ("basis", "grid"):
        data, _, _ = _anacont_two_orbitals([(1, 0), (0, 1)], (-1, 1), tail_order=3, positivity=positivity, **{"lambda": 1e-9})
        height[positivity] = np.max(-data[:, 0, 0].imag)
    assert height["grid"] > 1.5 * height["basis"]
