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
chi_loc of the HPhi solver (calc_Xloc_ph with only_chiloc) against the Lehmann representation
evaluated here by full diagonalization of the same Hamiltonian (read back from HPhi's input files).

Requires HPhi 4.0.0 or later (pair excitations with SpectrumNumOp/SpectrumNumBra > 1 in
HubbardGC and SpectrumProjectWindow); set DCORE_HPHI_PAIR_EXEC to its path. Skipped otherwise.
The case with four MPI ranks per HPhi run additionally needs an MPI build of HPhi and
DCORE_HPHI_PAIR_MPIRUN, the launcher with the rank count as the last token
(e.g. "mpirun --oversubscribe -np 4").
"""
import os
from itertools import product

import numpy
import pytest

from dcore._dispatcher import GfImFreq
from dcore.tools import make_block_gf
from dcore.impurity_solvers.hphi import HPhiSolver
from dcore.impurity_solvers.hphi_spectrum import chiloc_keys

HPHI = os.environ.get("DCORE_HPHI_PAIR_EXEC")
MPIRUN = os.environ.get("DCORE_HPHI_PAIR_MPIRUN")
pytestmark = pytest.mark.skipif(not HPHI, reason="needs DCORE_HPHI_PAIR_EXEC")


def _fock(n_so):
    dim = 2 ** n_so
    c = []
    for i in range(n_so):
        m = numpy.zeros((dim, dim))
        for state in range(dim):
            if state >> i & 1:
                m[state ^ (1 << i), state] = (-1) ** bin(state & ((1 << i) - 1)).count("1")
        c.append(m)
    return c


def _hamiltonian_from_hphi_input(n_site):
    """H from trans.def and interall.def; operator index = site + n_site * spin"""
    c = _fock(2 * n_site)
    cd = [m.T for m in c]
    idx = lambda site, spin: site + n_site * spin
    H = numpy.zeros((4 ** n_site,) * 2, dtype=complex)
    for line in open("trans.def").read().splitlines()[5:]:
        i, s1, j, s2, re, im = line.split()
        H -= (float(re) + 1j * float(im)) * cd[idx(int(i), int(s1))] @ c[idx(int(j), int(s2))]
    for line in open("interall.def").read().splitlines()[5:]:
        i, s1, j, s2, k, s3, l, s4, re, im = line.split()
        H += (float(re) + 1j * float(im)) * (cd[idx(int(i), int(s1))] @ c[idx(int(j), int(s2))]
                                             @ cd[idx(int(k), int(s3))] @ c[idx(int(l), int(s4))])
    return H, c, cd, idx


def _chiloc_lehmann(H, c, cd, idx, n_orb, beta, num_wb, spin_conserve=True):
    E, V = numpy.linalg.eigh(H)
    w = numpy.exp(-beta * (E - E.min()))
    w /= w.sum()
    om = 2 * numpy.pi * numpy.arange(num_wb) / beta
    flavor = lambda f: idx(f % n_orb, f // n_orb)
    dE = E[:, None] - E[None, :]                  # E_m - E_n
    dw = w[None, :] - w[:, None]                  # w_n - w_m
    out = {}
    for (p, q, r, s) in chiloc_keys(n_orb, spin_conserve):
        A = V.conj().T @ cd[flavor(p)] @ c[flavor(q)] @ V
        B = V.conj().T @ cd[flavor(s)] @ c[flavor(r)] @ V
        AB = A * B.T                              # A_mn B_nm
        chi = numpy.zeros(num_wb, dtype=complex)
        y = -beta * numpy.abs(dE)
        phi1 = numpy.where(numpy.abs(y) < 1e-12, 1.0, numpy.expm1(y) / numpy.where(y == 0, 1.0, y))
        chi[0] = numpy.sum(AB * beta * numpy.maximum(w[:, None], w[None, :]) * phi1)
        for k in range(1, num_wb):
            chi[k] = numpy.sum(AB * dw / (1j * om[k] + dE))
        chi[0] -= beta * numpy.sum(w * numpy.diag(A)) * numpy.sum(w * numpy.diag(B))
        out[(p, q, r, s)] = chi
    return out


@pytest.mark.parametrize("n_orb, n_bath, U, Up, J, hop_im, num_wb, window, beta, exct, mpi", [
    (1, 1, 2.0, 0.0, 0.0, 0.0, 1, 0.1, 5.0, None, False),   # static only (num_wb = 1, the default)
    (1, 1, 2.0, 0.0, 0.0, 0.0, 4, 0.1, 5.0, None, False),
    (2, 1, 2.0, 1.2, 0.4, 0.2, 4, 0.1, 5.0, None, False),   # complex inter-orbital hopping
    (2, 1, 2.0, 1.2, 0.4, 0.2, 4, 1.0, 5.0, None, False),   # wider window: more pairs treated exactly
    # low temperature, 10 of 64 eigenstates (complete multiplets; the next ones at E - E0 = 1.05):
    # the truncation error is of the order exp(-beta (E_10 - E_0))
    (1, 2, 2.0, 0.0, 0.0, 0.0, 3, 0.05, 20.0, 10, False),
    pytest.param(1, 1, 2.0, 0.0, 0.0, 0.0, 4, 0.1, 5.0, None, True,
                 marks=pytest.mark.skipif(not MPIRUN, reason="needs DCORE_HPHI_PAIR_MPIRUN")),
])
def test_chiloc(tmp_path, monkeypatch, capsys, n_orb, n_bath, U, Up, J, hop_im, num_wb, window, beta, exct, mpi):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DCORE_HPHI_INTERNAL_LOOP", "1")
    n_iw = 200
    f = lambda o, s: o + n_orb * s
    u_mat = numpy.zeros((2 * n_orb,) * 4)
    for a, b in product(range(n_orb), repeat=2):
        for s1, s2 in product(range(2), repeat=2):
            if a == b:
                if s1 != s2:
                    u_mat[f(a, s1), f(a, s2), f(a, s1), f(a, s2)] = U
            else:
                u_mat[f(a, s1), f(b, s2), f(a, s1), f(b, s2)] = Up
                u_mat[f(a, s1), f(b, s2), f(b, s1), f(a, s2)] = J
                if s1 != s2:
                    u_mat[f(a, s1), f(a, s2), f(b, s1), f(b, s2)] = J
    gf_struct = {'up': list(range(n_orb)), 'down': list(range(n_orb))}
    iw = 1j * (2 * numpy.arange(-n_iw, n_iw) + 1) * numpy.pi / beta
    h = numpy.array([[-0.8, 0.3 + 1j * hop_im], [0.3 - 1j * hop_im, -1.2]])[:n_orb, :n_orb]
    if n_bath == 2:
        h = numpy.array([[-1.0]])
    G0 = make_block_gf(GfImFreq, gf_struct, beta, n_iw)
    for b in ['up', 'down']:
        delta = sum(v ** 2 / (iw - e) for v, e in zip([0.6, 0.4], [-0.7, 0.9]))
        for n in range(2 * n_iw):
            G0[b].data[n] = numpy.linalg.inv((iw[n] - delta[n]) * numpy.eye(n_orb) - h)

    n_site = n_orb + n_bath
    numpy.random.seed(0)
    sol = HPhiSolver(beta, gf_struct, u_mat, n_iw)
    sol.set_G0_iw(G0)
    params = {'exec_path': HPHI, 'n_bath': n_bath, 'exct': exct or 4 ** n_site, 'fit_gtol': 1e-8,
              'only_chiloc': True, 'save_chiloc': 'default', 'chiloc_window': window}
    mpirun = "mpirun -np 1"
    if mpi:
        mpirun = MPIRUN
        params.update(n_procs_per_hphi=int(MPIRUN.split()[-1]), omp_num_threads=1)
    xloc, chi = sol.calc_Xloc_ph(None, mpirun, 2, num_wb, params)
    assert xloc is None
    assert set(chi) == set(chiloc_keys(n_orb))
    assert all(v.shape == (num_wb,) for v in chi.values())
    # all states, or complete windows of the thermally relevant states: no warning
    assert "may be too small for 'chiloc_window'" not in capsys.readouterr().err

    H, c, cd, idx = _hamiltonian_from_hphi_input(n_site)
    chi_ref = _chiloc_lehmann(H, c, cd, idx, n_orb, beta, num_wb)
    for k in chi_ref:
        assert numpy.abs(chi[k] - chi_ref[k]).max() < 1e-6, k
    # the test exercises nonzero static and imaginary components
    assert max(abs(v[0]) for v in chi_ref.values()) > 1e-2
    if hop_im:
        assert max(abs(v.imag).max() for v in chi_ref.values()) > 1e-4

    # X_loc is not supported
    with pytest.raises(NotImplementedError):
        sol.calc_Xloc_ph(None, "mpirun -np 1", 2, num_wb, dict(params, only_chiloc=False))


def _kanamori(n_orb, U, Up, J):
    f = lambda o, s: o + n_orb * s
    u_mat = numpy.zeros((2 * n_orb,) * 4)
    for a, b in product(range(n_orb), repeat=2):
        for s1, s2 in product(range(2), repeat=2):
            if a == b:
                if s1 != s2:
                    u_mat[f(a, s1), f(a, s2), f(a, s1), f(a, s2)] = U
            else:
                u_mat[f(a, s1), f(b, s2), f(a, s1), f(b, s2)] = Up
                u_mat[f(a, s1), f(b, s2), f(b, s1), f(a, s2)] = J
                if s1 != s2:
                    u_mat[f(a, s1), f(a, s2), f(b, s1), f(b, s2)] = J
    return u_mat


@pytest.mark.parametrize("n_orb, U, Up, J", [(1, 2.0, 0.0, 0.0), (2, 2.0, 1.2, 0.4)])
def test_chiloc_spin_orbit(tmp_path, monkeypatch, n_orb, U, Up, J):
    """Spin-orbit coupling (one block 'ud', spin-mixing one-body terms): all components"""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DCORE_HPHI_INTERNAL_LOOP", "1")
    beta, n_iw, num_wb, n_bath = 5.0, 200, 3, 1
    nf = 2 * n_orb
    gf_struct = {'ud': list(range(nf))}
    # levels, inter-orbital hopping, and spin mixing (flavor = orb + n_orb * spin)
    h = numpy.diag([-0.8, -1.2][:n_orb] * 2).astype(complex)
    for o in range(n_orb):
        h[o, o + n_orb] = 0.25 + 0.1j
        h[o + n_orb, o] = 0.25 - 0.1j
    if n_orb == 2:
        h[0, 1] = h[1, 0] = h[2, 3] = h[3, 2] = 0.3
    iw = 1j * (2 * numpy.arange(-n_iw, n_iw) + 1) * numpy.pi / beta
    G0 = make_block_gf(GfImFreq, gf_struct, beta, n_iw)
    delta = 0.6 ** 2 / (iw - 0.5)
    for n in range(2 * n_iw):
        G0['ud'].data[n] = numpy.linalg.inv((iw[n] - delta[n]) * numpy.eye(nf) - h)

    n_site = n_orb + n_bath
    numpy.random.seed(0)
    sol = HPhiSolver(beta, gf_struct, _kanamori(n_orb, U, Up, J), n_iw)
    assert sol.use_spin_orbit
    sol.set_G0_iw(G0)
    params = {'exec_path': HPHI, 'n_bath': n_bath, 'exct': 4 ** n_site, 'fit_gtol': 1e-8,
              'only_chiloc': True, 'save_chiloc': 'default'}
    xloc, chi = sol.calc_Xloc_ph(None, "mpirun -np 1", 2, num_wb, params)
    assert xloc is None
    # all components (independent enumeration)
    assert set(chi) == set(product(range(2 * n_orb), repeat=4))

    H, c, cd, idx = _hamiltonian_from_hphi_input(n_site)
    # the Hamiltonian mixes the spins
    assert any(l.split()[1] != l.split()[3] for l in open("trans.def").read().splitlines()[5:])
    chi_ref = _chiloc_lehmann(H, c, cd, idx, n_orb, beta, num_wb, spin_conserve=False)
    for k in chi_ref:
        assert numpy.abs(chi[k] - chi_ref[k]).max() < 1e-6, k
    # components that vanish without spin-orbit coupling are nonzero
    spin = lambda f_: f_ // n_orb
    mixed = [k for k in chi_ref if spin(k[0]) + spin(k[3]) != spin(k[1]) + spin(k[2])]
    assert max(numpy.abs(chi_ref[k]).max() for k in mixed) > 1e-3


@pytest.mark.parametrize("mpi", [False, pytest.param(True, marks=pytest.mark.skipif(
    not MPIRUN, reason="needs DCORE_HPHI_PAIR_MPIRUN"))])
def test_chiloc_spin_orbit_atomic(tmp_path, monkeypatch, mpi):
    """Two orbitals with spin-orbit coupling and no bath: the reference Hamiltonian is built here
    from h and the interaction tensor in DCore's flavor order (orb + n_orb * spin)"""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DCORE_HPHI_INTERNAL_LOOP", "1")
    beta, n_iw, num_wb, n_orb = 5.0, 4000, 3, 2   # large n_iw: accurate extraction of H0 from G0
    nf = 2 * n_orb
    h = numpy.diag([-0.8, -1.2, -0.8, -1.2]).astype(complex)
    h[0, 3], h[3, 0] = 0.3 + 0.2j, 0.3 - 0.2j     # orbital 0 up <-> orbital 1 down
    h[1, 2], h[2, 1] = 0.15j, -0.15j             # orbital 1 up <-> orbital 0 down
    h[0, 1] = h[1, 0] = h[2, 3] = h[3, 2] = 0.2
    u_mat = _kanamori(n_orb, 2.0, 1.2, 0.4)
    gf_struct = {'ud': list(range(nf))}
    iw = 1j * (2 * numpy.arange(-n_iw, n_iw) + 1) * numpy.pi / beta
    G0 = make_block_gf(GfImFreq, gf_struct, beta, n_iw)
    for n in range(2 * n_iw):
        G0['ud'].data[n] = numpy.linalg.inv(iw[n] * numpy.eye(nf) - h)
    sol = HPhiSolver(beta, gf_struct, u_mat, n_iw)
    sol.set_G0_iw(G0)
    params = {'exec_path': HPHI, 'n_bath': 0, 'exct': 4 ** n_orb, 'only_chiloc': True, 'save_chiloc': 'default'}
    mpirun = "mpirun -np 1"
    if mpi:
        mpirun = MPIRUN
        params.update(n_procs_per_hphi=int(MPIRUN.split()[-1]), omp_num_threads=1)
    xloc, chi = sol.calc_Xloc_ph(None, mpirun, 2, num_wb, params)

    # H = sum h_ij c^+_i c_j + (1/2) sum U_1234 c^+_1 c^+_2 c_4 c_3, flavor = orb + n_orb * spin
    c = _fock(nf)
    cd = [m.T for m in c]
    H = sum(h[i, j] * cd[i] @ c[j] for i in range(nf) for j in range(nf))
    for i1, i2, i3, i4 in product(range(nf), repeat=4):
        if u_mat[i1, i2, i3, i4] != 0:
            H = H + 0.5 * u_mat[i1, i2, i3, i4] * cd[i1] @ cd[i2] @ c[i4] @ c[i3]
    chi_ref = _chiloc_lehmann(H, c, cd, lambda site, spin: site + n_orb * spin, n_orb, beta, num_wb,
                              spin_conserve=False)
    assert set(chi) == set(chi_ref) == set(product(range(nf), repeat=4))
    for k in chi_ref:
        assert numpy.abs(chi[k] - chi_ref[k]).max() < 1e-6, k
    spin = lambda f_: f_ // n_orb
    mixed = [k for k in chi_ref if spin(k[0]) + spin(k[3]) != spin(k[1]) + spin(k[2])]
    assert max(numpy.abs(chi_ref[k]).max() for k in mixed) > 1e-3

