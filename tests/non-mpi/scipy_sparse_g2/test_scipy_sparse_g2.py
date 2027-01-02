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
Tests of the two-particle Green's function X_loc and chi_loc computed by the
scipy/sparse solver (dcore.impurity_solvers.ed_two_particle).

Definitions (note/bse.tex):
    X_{pqrs}(nu, nu', Omega) = < c^+_p ; c_q ; c^+_s ; c_r >  (disconnected part included)
    chi_{pqrs}(Omega)        = < c^+_p c_q ; c^+_s c_r >      (connected part)

Flavor index: 0 = up, 1 = down (one orbital); bath sites follow.
"""

import numpy as np
import scipy.linalg
import pytest
from itertools import product, permutations

from dcore.impurity_solvers.ed_two_particle import (
    BlockOperator, EigenSystem, four_point_gf, four_point_gf_box,
    xloc_ph, xloc_ph_box, chiloc_ph, chiloc_ph_krylov, ph_keys, ph_frequencies_box)


# ---------------------------------------------------------------------------
# Small dense ED for tests

def _fock_cdag(n_so):
    cd = np.array([[0, 0], [1, 0]], dtype=float)
    I = np.eye(2)
    F = np.diag([1.0, -1.0])
    ops = []
    for i in range(n_so):
        m = np.ones((1, 1))
        for f in [I] * i + [cd] + [F] * (n_so - i - 1):
            m = np.kron(m, f)
        ops.append(m)
    return ops


def _anderson(U, eps_d, V, eps_b):
    """Single-orbital Anderson model. Order: imp_up, imp_dn, bath_up..., bath_dn..."""
    nb = len(V)
    nso = 2 * (1 + nb)
    h0 = np.zeros((nso, nso))
    h0[0, 0] = h0[1, 1] = eps_d
    for k in range(nb):
        iu, idn = 2 + k, 2 + nb + k
        h0[iu, iu] = h0[idn, idn] = eps_b[k]
        h0[0, iu] = h0[iu, 0] = V[k]
        h0[1, idn] = h0[idn, 1] = V[k]
    umat = np.zeros((2, 2, 2, 2))
    umat[0, 1, 0, 1] = umat[1, 0, 1, 0] = U
    return h0, umat


def _solve(h0, umat, beta, n_imp=2):
    n_so = h0.shape[0]
    Cd = _fock_cdag(n_so)
    C = [m.T for m in Cd]
    H = np.zeros((2 ** n_so,) * 2)
    for i, j in product(range(n_so), repeat=2):
        if h0[i, j] != 0:
            H += h0[i, j] * Cd[i] @ C[j]
    for i, j, k, l in product(range(umat.shape[0]), repeat=4):
        if umat[i, j, k, l] != 0:
            H += 0.5 * umat[i, j, k, l] * Cd[i] @ Cd[j] @ C[l] @ C[k]
    nocc = np.array([bin(s).count('1') for s in range(2 ** n_so)])
    blocks = [np.nonzero(nocc == N)[0] for N in range(n_so + 1)]
    E, U = [], []
    for idx in blocks:
        e, u = np.linalg.eigh(H[np.ix_(idx, idx)])
        E.append(e)
        U.append(u)
    eig = EigenSystem(E, beta)

    def block_op(Mf, dN):
        mats = {}
        for b, idx in enumerate(blocks):
            bt = b + dN
            if 0 <= bt <= n_so:
                mats[b] = (bt, U[bt].T @ Mf[np.ix_(blocks[bt], idx)] @ U[b])
        return BlockOperator(mats)

    cdag = [block_op(Cd[i], +1) for i in range(n_imp)]
    c = [block_op(C[i], -1) for i in range(n_imp)]
    quad = {}
    for i, j in product(range(n_imp), repeat=2):
        Q = Cd[i] @ C[j]
        quad[(i, j)] = [U[b].T @ Q[np.ix_(idx, idx)] @ U[b] for b, idx in enumerate(blocks)]
    return dict(eig=eig, cdag=cdag, c=c, quad=quad, H=H, Cd=Cd, C=C)


def _expm_stack(a):
    """expm of a stack of matrices (SciPy < 1.9 accepts only a single matrix)"""
    try:
        return scipy.linalg.expm(a)
    except ValueError:
        return np.array([scipy.linalg.expm(m) for m in a])


def _brute_force_four_point(sys_, ops_fock, freqs, beta):
    """
    Independent reference: sum over all quadruples of eigenstates and all time
    orderings; the ordered time integral is the divided difference of exp(beta t),
    evaluated as a matrix exponential of a bidiagonal matrix (no special
    treatment of degenerate/anomalous terms).
    """
    e, V = np.linalg.eigh(sys_['H'])
    e0 = e.min()
    Z = np.sum(np.exp(-beta * (e - e0)))
    A = [V.T @ o @ V for o in ops_fock]
    out = np.zeros(freqs.shape[1], dtype=complex)
    for perm in permutations(range(3)):
        sgn = np.linalg.det(np.eye(3)[list(perm)])
        O = [A[perm[0]], A[perm[1]], A[perm[2]], A[3]]
        T = np.einsum('ab,bc,cd,da->abcd', *O)
        a, b, c, d = np.argwhere(np.abs(T) > 1e-14).T
        coef = T[a, b, c, d]
        # nodes shifted by E_a - e0 (absorbs the Boltzmann factor)
        x_real = np.array([np.zeros_like(a, dtype=float), e[a] - e[b], e[a] - e[c], e[a] - e[d]]).T - (e[a] - e0)[:, None]
        Mb = np.zeros((a.size, 4, 4), dtype=complex)
        Mb[:, [0, 1, 2], [1, 2, 3]] = 1.0
        for g in range(freqs.shape[1]):
            m = freqs[list(perm), g]
            Om = np.array([0, m[0], m[0] + m[1], m[0] + m[1] + m[2]])
            Mb[:, np.arange(4), np.arange(4)] = x_real + 1j * np.pi / beta * Om[None, :]
            dd = _expm_stack(beta * Mb)[:, 0, 3]
            out[g] += sgn * np.sum(coef * dd) / Z
    return out


def _box(nwf, nwb):
    return [a.reshape(nwb, 2 * nwf, 2 * nwf) for a in ph_frequencies_box(nwf, nwb)]


def _ph_freqs(wb, wf1, wf2):
    m_nu, m_nup, m_om = 2 * wf1 + 1, 2 * wf2 + 1, 2 * wb
    return np.array([-m_nu, m_nu + m_om, -m_nup - m_om])


# ---------------------------------------------------------------------------
# Lehmann representation vs brute force

def test_lehmann_vs_brute_force():
    beta = 3.0
    h0, umat = _anderson(U=2.0, eps_d=-0.7, V=[0.6], eps_b=[0.3])
    s = _solve(h0, umat, beta)
    nwf, nwb = 2, 2   # includes Omega = 0, nu = nu' and nu = -nu' - Omega
    wb, wf1, wf2 = [a.ravel() for a in _box(nwf, nwb)]
    freqs = _ph_freqs(wb, wf1, wf2)
    for (p, q, r, t) in [(0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1)]:
        ops = [s['cdag'][p], s['c'][q], s['cdag'][t], s['c'][r]]
        ref = _brute_force_four_point(s, [s['Cd'][p], s['C'][q], s['Cd'][t], s['C'][r]], freqs, beta)
        flat = four_point_gf(s['eig'], ops, freqs, weight_threshold=0)
        box = four_point_gf_box(s['eig'], ops, [(-1, 0, 0), (1, 0, 1), (0, -1, -1)],
                                2 * np.arange(-nwf, nwf) + 1, 2 * np.arange(-nwf, nwf) + 1,
                                2 * np.arange(nwb), weight_threshold=0).ravel()
        assert np.abs(flat - ref).max() < 1e-12
        assert np.abs(box - ref).max() < 1e-12

        if (p, q, r, t) != (0, 0, 1, 1):
            continue
        # many small chunks (of pairs and of frequencies) give the same result
        for max_elements in [500, 50, 3]:
            flat_c = four_point_gf(s['eig'], ops, freqs, weight_threshold=0, max_elements=max_elements)
            box_c = four_point_gf_box(s['eig'], ops, [(-1, 0, 0), (1, 0, 1), (0, -1, -1)],
                                      2 * np.arange(-nwf, nwf) + 1, 2 * np.arange(-nwf, nwf) + 1,
                                      2 * np.arange(nwb), weight_threshold=0,
                                      max_elements=max_elements).ravel()
            assert np.abs(flat_c - ref).max() < 1e-12
            assert np.abs(box_c - ref).max() < 1e-12
        assert np.abs(box_c - ref).max() < 1e-12


# ---------------------------------------------------------------------------
# U = 0: Wick's theorem

def test_box_tiling():
    # Splitting Omega (including a partial last tile) and the fermionic axes
    # (of different lengths) to bound the temporaries gives the same result.
    beta = 3.0
    s = _solve(*_anderson(U=2.0, eps_d=-0.7, V=[0.6], eps_b=[0.3]), beta)
    ops = [s['cdag'][0], s['c'][0], s['cdag'][1], s['c'][1]]
    nwf, nwb = 3, 5
    args = ([(-1, 0, 0), (1, 0, 1), (0, -1, -1)], 2 * np.arange(-nwf, nwf) + 1,
            2 * np.arange(-nwf, nwf + 1) + 1, 2 * np.arange(nwb))
    ref = four_point_gf_box(s['eig'], ops, *args, weight_threshold=0)
    for max_elements in [200, 40, 3]:
        x = four_point_gf_box(s['eig'], ops, *args, weight_threshold=0, max_elements=max_elements)
        assert np.abs(x - ref).max() < 1e-13


@pytest.mark.parametrize("box", [True, False])
def test_noninteracting_wick(box):
    beta = 5.0
    h0, umat = _anderson(U=0.0, eps_d=-0.3, V=[0.5, 0.4], eps_b=[0.8, -1.1])
    s = _solve(h0, umat, beta)
    nwf, nwb = 6, 3
    keys = ph_keys(2, True)
    if box:
        X = xloc_ph_box(s['eig'], s['cdag'], s['c'], keys, nwf, nwb, weight_threshold=0)
    else:
        X = xloc_ph(s['eig'], s['cdag'], s['c'], keys, *_box(nwf, nwb), weight_threshold=0)

    def G(i, j, n):
        return np.linalg.inv(1j * (2 * n + 1) * np.pi / beta * np.eye(h0.shape[0]) - h0)[i, j]

    for (p, q, r, t), v in X.items():
        ref = np.zeros_like(v)
        for b, i1, i2 in np.ndindex(v.shape):
            f1, f2 = i1 - nwf, i2 - nwf
            if b == 0:
                ref[b, i1, i2] += G(q, p, f1) * G(r, t, f2)
            if f1 == f2:
                ref[b, i1, i2] -= G(q, t, f1 + b) * G(r, p, f1)
        assert np.abs(v - ref).max() < 1e-12


# ---------------------------------------------------------------------------
# Atomic limit at half filling

def _F_atomic(n, n2, b, spin, U, beta):
    """
    Full vertex of the half-filled Hubbard atom, Rohringer, Valli, Toschi,
    PRB 86, 125114 (2012), Eqs. (30) and (31).
    """
    nu, nup, om = (2 * n + 1) * np.pi / beta, (2 * n2 + 1) * np.pi / beta, 2 * b * np.pi / beta
    d = lambda c: 1.0 if c else 0.0
    if spin == 'uu':
        return (-beta * U ** 2 / 4 * (d(n == n2) - d(b == 0)) / (nu ** 2 * (nup + om) ** 2)
                * (nu ** 2 + U ** 2 / 4) * ((nup + om) ** 2 + U ** 2 / 4))
    num = nu ** 2 + (nu + om) ** 2 + (nup + om) ** 2 + nup ** 2
    den = nu * (nu + om) * (nup + om) * nup
    return (-U + U ** 3 / 8 * num / den + 3 * U ** 5 / 16 / den
            + beta * U ** 2 / 4 / (1 + np.exp(beta * U / 2)) * (2 * d(n == -n2 - 1 - b) + d(b == 0))
            / ((nu + om) ** 2 * (nup + om) ** 2) * ((nu + om) ** 2 + U ** 2 / 4) * ((nup + om) ** 2 + U ** 2 / 4)
            - beta * U ** 2 / 4 / (1 + np.exp(-beta * U / 2)) * (2 * d(n == n2) + d(b == 0))
            / (nu ** 2 * (nup + om) ** 2) * (nu ** 2 + U ** 2 / 4) * ((nup + om) ** 2 + U ** 2 / 4))


@pytest.mark.parametrize("U, beta", [(2.0, 5.0), (1.0, 20.0)])
def test_atomic_limit(U, beta):
    """
    chi^{nu nu' Omega} of Rohringer et al. [Eq. (7a)] uses the same operator
    order and Fourier convention as X_loc, with the disconnected part
    subtracted and without the 1/beta factor:
        chi = beta * (X - delta_{Omega,0} G G).
    It is related to the full vertex by
        chi_{ss'} = -beta G(nu) G(nu+Omega) delta_{nu nu'} delta_{ss'}
                    + G(nu) G(nu+Omega) F_{ss'} G(nu') G(nu'+Omega),
    where F is given by Eqs. (30) and (31) of that paper.
    NOTE: Eq. (9) of the paper is printed with a minus sign in front of the
    GGFGG term.  The sign of Eqs. (30)-(31) is opposite to that convention
    (Eqs. (22a)-(24) give F_{up,down} = +U at first order, while Eq. (31) starts
    with -U); first-order perturbation theory gives chi_{up,down} = -U GGGG,
    consistent with the plus sign used here.
    """
    h0 = np.diag([-U / 2, -U / 2])
    umat = np.zeros((2, 2, 2, 2))
    umat[0, 1, 0, 1] = umat[1, 0, 1, 0] = U
    s = _solve(h0, umat, beta)
    nwf, nwb = 6, 3
    X = xloc_ph_box(s['eig'], s['cdag'], s['c'], [(0, 0, 0, 0), (0, 0, 1, 1)], nwf, nwb, weight_threshold=0)

    def G(n):
        iw = 1j * (2 * n + 1) * np.pi / beta
        return 0.5 / (iw - U / 2) + 0.5 / (iw + U / 2)

    for key, spin in [((0, 0, 0, 0), 'uu'), ((0, 0, 1, 1), 'ud')]:
        v = X[key]
        for b, i1, i2 in np.ndindex(v.shape):
            f1, f2 = i1 - nwf, i2 - nwf
            chi_ed = beta * (v[b, i1, i2] - (G(f1) * G(f2) if b == 0 else 0))
            g1, g2 = G(f1) * G(f1 + b), G(f2) * G(f2 + b)
            chi_ref = g1 * _F_atomic(f1, f2, b, spin, U, beta) * g2
            if spin == 'uu' and f1 == f2:
                chi_ref -= beta * g1
            assert abs(chi_ed - chi_ref) < 1e-11 * max(1.0, abs(chi_ref))


# ---------------------------------------------------------------------------
# Sum rule: chi_loc(Omega) = beta^{-1} sum_{nu, nu'} [X - delta_{Omega,0} G G]

def test_chiloc_sum_rule():
    beta = 4.0
    nwb = 3
    h0, umat = _anderson(U=2.5, eps_d=-1.0, V=[0.5], eps_b=[0.4])
    s = _solve(h0, umat, beta)
    keys = [(0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1)]
    chi = chiloc_ph(s['eig'], s['quad'], keys, nwb)
    # the kernel built for chunks of frequencies gives the same result
    chi_c = chiloc_ph(s['eig'], s['quad'], keys, nwb, max_elements=1)
    for k in keys:
        assert np.abs(chi_c[k] - chi[k]).max() < 1e-13

    # interacting G from the Lehmann representation
    e, V = np.linalg.eigh(s['H'])
    w = np.exp(-beta * (e - e.min()))
    w /= w.sum()

    def G(i, j, n):
        ci, cdj = V.T @ s['C'][i] @ V, V.T @ s['Cd'][j] @ V
        iw = 1j * (2 * n + 1) * np.pi / beta
        return np.sum(ci * cdj.T * (w[:, None] + w[None, :]) / (iw + e[:, None] - e[None, :]))

    sums = {}
    for nwf in [16, 32]:
        X = xloc_ph_box(s['eig'], s['cdag'], s['c'], keys, nwf, nwb)
        for (p, q, r, t) in keys:
            v = X[(p, q, r, t)].copy()
            g1 = np.array([G(q, p, n) for n in range(-nwf, nwf)])
            g2 = np.array([G(r, t, n) for n in range(-nwf, nwf)])
            v[0] -= g1[:, None] * g2[None, :]
            sums[(nwf, (p, q, r, t))] = v.sum(axis=(1, 2)) / beta

    for k in keys:
        err16 = np.abs(sums[(16, k)] - chi[k]).max()
        err32 = np.abs(sums[(32, k)] - chi[k]).max()
        # truncation error of the box decays as 1/num_wf
        assert 1.8 < err16 / err32 < 2.2
        # Richardson extrapolation removes the leading 1/num_wf term
        rich = 2 * sums[(32, k)] - sums[(16, k)]
        assert np.abs(rich - chi[k]).max() < 0.05 * err32


# ---------------------------------------------------------------------------
# Symmetries

def test_symmetries():
    beta = 5.0
    nwf, nwb = 4, 3
    # particle-hole symmetric model (eps_d = -U/2, symmetric bath)
    U = 2.0
    h0, umat = _anderson(U=U, eps_d=-U / 2, V=[0.5, 0.5], eps_b=[-0.7, 0.7])
    s = _solve(h0, umat, beta)
    keys = ph_keys(2, True)
    X = xloc_ph_box(s['eig'], s['cdag'], s['c'], keys, nwf, nwb)

    # spin flip and SU(2): transverse = longitudinal (up-up minus up-down)
    assert np.allclose(X[(0, 0, 0, 0)], X[(1, 1, 1, 1)], atol=1e-12)
    assert np.allclose(X[(0, 0, 1, 1)], X[(1, 1, 0, 0)], atol=1e-12)
    assert np.allclose(X[(0, 1, 0, 1)], X[(0, 0, 0, 0)] - X[(0, 0, 1, 1)], atol=1e-12)
    assert np.allclose(X[(1, 0, 1, 0)], X[(0, 1, 0, 1)], atol=1e-12)

    # real at particle-hole symmetry
    for v in X.values():
        assert np.abs(v.imag).max() < 1e-12

    # chi_loc: SU(2) and realness
    chi = chiloc_ph(s['eig'], s['quad'], keys, nwb)
    assert np.allclose(chi[(0, 1, 0, 1)], chi[(0, 0, 0, 0)] - chi[(0, 0, 1, 1)], atol=1e-12)
    for v in chi.values():
        assert np.abs(v.imag).max() < 1e-12

    # away from particle-hole symmetry (generic frequencies incl. negative Omega)
    h0, umat = _anderson(U=U, eps_d=-0.4, V=[0.5, 0.3], eps_b=[-0.6, 0.9])
    s = _solve(h0, umat, beta)
    rng = np.random.default_rng(0)
    wb = rng.integers(-3, 4, size=40)
    wf1 = rng.integers(-5, 5, size=40)
    wf2 = rng.integers(-5, 5, size=40)
    for (p, q, r, t) in [(0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1)]:
        x = xloc_ph(s['eig'], s['cdag'], s['c'], [(p, q, r, t)], wb, wf1, wf2)[(p, q, r, t)]
        # exchange of the two pairs: X_{pqrs}(nu, nu', W) = X_{srqp}(nu'+W, nu+W, -W)
        x_swap = xloc_ph(s['eig'], s['cdag'], s['c'], [(t, r, q, p)], -wb, wf2 + wb, wf1 + wb)[(t, r, q, p)]
        assert np.allclose(x, x_swap, atol=1e-12)
        # real Hamiltonian: X(nu, nu', W)^* = X(-nu, -nu', -W)
        x_neg = xloc_ph(s['eig'], s['cdag'], s['c'], [(p, q, r, t)], -wb, -wf1 - 1, -wf2 - 1)[(p, q, r, t)]
        assert np.allclose(x.conj(), x_neg, atol=1e-12)


# ---------------------------------------------------------------------------
# Through the solver interface (ScipySolver.calc_Xloc_ph / calc_Xloc_ph_sparse)

def _make_solver(U, n_bath, beta=5.0, n_iw=200):
    from dcore._dispatcher import GfImFreq
    from dcore.impurity_solvers.scipy_sparse import ScipySolver
    from dcore.tools import make_block_gf
    gf_struct = {'up': [0], 'down': [0]}
    u_mat = np.zeros((2, 2, 2, 2))
    u_mat[0, 1, 0, 1] = u_mat[1, 0, 1, 0] = U
    sol = ScipySolver(beta, gf_struct, u_mat, n_iw)
    G0 = make_block_gf(GfImFreq, gf_struct, beta, n_iw)
    iw = 1j * (2 * np.arange(-n_iw, n_iw) + 1) * np.pi / beta
    delta = sum(v ** 2 / (iw - e) for v, e in zip([0.6, 0.4][:n_bath], [-0.7, 0.9][:n_bath]))
    for b in ['up', 'down']:
        G0[b].data[:, 0, 0] = 1 / (iw - (-U / 2 + 0.2) - delta)
    sol.set_G0_iw(G0)
    return sol


def test_solver_noninteracting(tmp_path, monkeypatch):
    """U = 0: X_loc = Wick product of the solver's own Gimp (independent of bath fitting)"""
    monkeypatch.chdir(tmp_path)
    nwf, nwb = 5, 3
    sol = _make_solver(U=0.0, n_bath=2)
    params = {'n_bath': 2, 'fit_gtol': 1e-8, 'g2_weight_threshold': 1e-14}
    X, chi = sol.calc_Xloc_ph(None, "", nwf, nwb, params)
    assert len(X) == 6 and len(chi) == 6
    G = sol.get_Gimp_iw()
    g = {0: G['up'].data[:, 0, 0], 1: G['down'].data[:, 0, 0]}
    w0 = G['up'].data.shape[0] // 2

    def gg(i, j, n):
        return g[i][w0 + n] if i == j else 0.0

    for (p, q, r, t), v in X.items():
        assert v.shape == (nwb, 2 * nwf, 2 * nwf)
        for b, i1, i2 in np.ndindex(v.shape):
            f1, f2 = i1 - nwf, i2 - nwf
            ref = (gg(q, p, f1) * gg(r, t, f2) if b == 0 else 0) - (gg(q, t, f1 + b) * gg(r, p, f1) if f1 == f2 else 0)
            assert abs(v[b, i1, i2] - ref) < 1e-10


@pytest.mark.parametrize("n_bath", [0, 2])
def test_solver_interacting(tmp_path, monkeypatch, n_bath):
    """X_loc and chi_loc from the solver agree with ED of the Hamiltonian the solver used"""
    monkeypatch.chdir(tmp_path)
    nwf, nwb = 4, 3
    beta = 5.0
    sol = _make_solver(U=2.0, n_bath=n_bath, beta=beta)
    params = {'n_bath': n_bath, 'fit_gtol': 1e-8}
    X, chi = sol.calc_Xloc_ph(None, "", nwf, nwb, params)

    h0_full = np.load("h0.in.npy").real
    umat = np.load("umat.in.npy").real
    s = _solve(h0_full, umat, beta)
    keys = ph_keys(2, True)
    X_ref = xloc_ph_box(s['eig'], s['cdag'], s['c'], keys, nwf, nwb)
    chi_ref = chiloc_ph(s['eig'], s['quad'], keys, nwb)
    for k in keys:
        assert np.abs(X[k] - X_ref[k]).max() < 1e-9
        assert np.abs(chi[k] - chi_ref[k]).max() < 1e-9

    # only chi_loc
    X2, chi2 = sol.calc_Xloc_ph(None, "", nwf, nwb, dict(params, only_chiloc=True))
    assert X2 is None
    np.testing.assert_allclose(np.load("h0.in.npy").real, h0_full)   # the bath fitting is reproducible
    for k in keys:
        assert np.abs(chi2[k] - chi_ref[k]).max() < 1e-9

    # old calling convention (only_chiloc as the 6th positional argument)
    X4, chi4 = sol.calc_Xloc_ph(None, "", nwf, nwb, params, True)
    assert X4 is None and set(chi4) == set(keys)

    # chi_loc not requested ([bse] save_chiloc = False)
    X3, chi3 = sol.calc_Xloc_ph(None, "", nwf, nwb, dict(params, save_chiloc='False'))
    assert chi3 is None and set(X3) == set(keys)

    # sparse sampling: (wf1, wf2, wb) indexed by odd/even integers
    rng = np.random.default_rng(1)
    wb = 2 * rng.integers(0, nwb, size=20)
    wf1 = 2 * rng.integers(-nwf, nwf, size=20) + 1
    wf2 = 2 * rng.integers(-nwf, nwf, size=20) + 1
    Xs, chis = sol.calc_Xloc_ph_sparse(None, "", (wf1, wf2, wb), nwb, params)
    h0_3 = np.load("h0.in.npy").real
    s3 = _solve(h0_3, umat, beta)
    Xs_ref = xloc_ph(s3['eig'], s3['cdag'], s3['c'], keys, wb // 2, wf1 // 2, wf2 // 2)
    for k in keys:
        assert Xs[k].shape == (20,)
        assert np.abs(Xs[k] - Xs_ref[k]).max() < 1e-9

    # the same points in the form of dcore_bse: rows (wb, wf1, wf2) in Matsubara indices
    freqs_bse = np.array([wb // 2, wf1 // 2, wf2 // 2]).T
    Xb, chib = sol.calc_Xloc_ph_sparse(None, "", freqs_bse, nwb, dict(params, save_chiloc='False'))
    assert chib is None
    np.testing.assert_allclose(np.load("h0.in.npy").real, h0_3)
    for k in keys:
        assert np.abs(Xb[k] - Xs_ref[k]).max() < 1e-9
    Xn, chin = sol.calc_Xloc_ph_sparse(None, "", freqs_bse, nwb,
                                       dict(params, only_chiloc=True, save_chiloc='False'))
    assert Xn is None and set(chin) == set(keys)


def _random_sectors(n_site, seed, cplx, k):
    """Random model with an interaction on site 0 and spin mixing (sectors by N only)"""
    import scipy.sparse as sps
    rng = np.random.default_rng(seed)
    n_so = 2 * n_site
    cd = [sps.csr_matrix(m) for m in _fock_cdag(n_so)]
    c = [m.conj().T.tocsr() for m in cd]
    h = rng.normal(size=(n_site, n_site)) + (1j * rng.normal(size=(n_site, n_site)) if cplx else 0)
    h = (h + h.conj().T) / 2
    H = 0.3 * (cd[0] @ c[n_site] + cd[n_site] @ c[0])
    for sp_ in range(2):
        for i, j in product(range(n_site), repeat=2):
            H = H + h[i, j] * cd[i + n_site * sp_] @ c[j + n_site * sp_]
    H = sps.csr_matrix(H + 3.0 * (cd[0] @ c[0]) @ (cd[n_site] @ c[n_site]))
    occ = np.array([bin(st).count("1") for st in range(2 ** n_so)])
    full, trunc, idx = [], [], []
    for N in range(n_so + 1):
        ii = np.flatnonzero(occ == N)
        Hs = H[ii][:, ii]
        e, u = scipy.linalg.eigh(Hs.toarray())
        idx.append(ii)
        full.append(dict(H=Hs, E=e, V=u))
        trunc.append(dict(H=Hs, E=e[:k], V=u[:, :k]))

    def pair_op(b, i, j):
        return (cd[i] @ c[j])[idx[b]][:, idx[b]]
    keys = [tuple([0, n_site][x] for x in key) for key in ph_keys(2, False)]
    return full, trunc, pair_op, keys


def _chiloc_truncated_ref(beta, full, trunc, pair_op, keys, num_wb):
    """Lehmann sum over all states with the Boltzmann weights only on the computed (trunc) states"""
    e_c = np.concatenate([t['E'] for t in trunc])
    e0 = e_c.min()
    z = np.exp(-beta * (e_c - e0)).sum()
    om = 2 * np.pi * np.arange(num_wb) / beta
    out = {}
    for (p, q, r, s) in keys:
        val = np.zeros(num_wb, dtype=complex)
        ea = eb = 0
        for b, (f, t) in enumerate(zip(full, trunc)):
            E, V, k = f['E'], f['V'], t['E'].size
            inside = np.arange(E.size) < k
            w = np.where(inside, np.exp(-beta * (E - e0)) / z, 0.0)
            A = V.conj().T @ (pair_op(b, p, q) @ V)
            B = V.conj().T @ (pair_op(b, s, r) @ V)
            AB, dE, dw = A * B.T, E[:, None] - E[None, :], w[None, :] - w[:, None]
            y = -beta * np.abs(dE)
            k_in = beta * np.maximum(w[:, None], w[None, :]) * np.where(
                np.abs(y) < 1e-12, 1.0, np.expm1(y) / np.where(y == 0, 1.0, y))
            safe = np.abs(dE) > 1e-12
            k_out = np.where(safe, dw / np.where(safe, dE, 1.0), 0.0)
            val[0] += np.sum(AB * np.where(inside[:, None] & inside[None, :], k_in, k_out))
            for iw in range(1, num_wb):
                val[iw] += np.sum(AB * dw / (1j * om[iw] + dE))
            ea += np.sum(w * np.diag(A))
            eb += np.sum(w * np.diag(B))
        val[0] -= beta * ea * eb
        out[(p, q, r, s)] = val
    return out


@pytest.mark.parametrize("n_site, beta, k, cplx", [(3, 5.0, 4, False), (3, 5.0, 4, True), (4, 2.0, 6, False)])
def test_chiloc_krylov(n_site, beta, k, cplx):
    """The Krylov path of chi_loc is exact given the computed states (the others are empty; no cut_weight)"""
    num_wb = 4
    full, trunc, pair_op, keys = _random_sectors(n_site, 1, cplx, k)
    ref = _chiloc_truncated_ref(beta, full, trunc, pair_op, keys, num_wb)
    got = chiloc_ph_krylov(beta, trunc, pair_op, keys, num_wb, rtol=1e-12, cut_weight=None)
    for key in keys:
        assert np.abs(got[key] - ref[key]).max() < 1e-10, key
    # with all states computed, it is the Lehmann sum
    eig = EigenSystem([f['E'] for f in full], beta)
    quad = {(i, j): [f['V'].conj().T @ (pair_op(b, i, j) @ f['V']) for b, f in enumerate(full)]
            for i, j in product([0, n_site], repeat=2)}
    lehmann = chiloc_ph(eig, quad, keys, num_wb)
    got_full = chiloc_ph_krylov(beta, full, pair_op, keys, num_wb)
    # the computed states are not enough (cut_weight)
    with pytest.raises(RuntimeError, match="Increase n_eigen"):
        chiloc_ph_krylov(beta, trunc, pair_op, keys, num_wb)
    for key in keys:
        assert np.abs(got_full[key] - lehmann[key]).max() < 1e-12


@pytest.mark.parametrize("cplx", [False, True])
def test_chiloc_krylov_cut_weight(cplx):
    """With cut_weight, the computed states of small weight are treated like the states not computed"""
    beta, num_wb, k = 5.0, 4, 6
    full, trunc, pair_op, keys = _random_sectors(3, 2, cplx, k)
    eig = EigenSystem([t['E'] for t in trunc], beta)
    incomplete = [b for b, t in enumerate(trunc) if t['E'].size < full[b]['E'].size]
    cut = 1.5 * max(eig.weights[b][-1] for b in incomplete)
    kept = [t if b not in incomplete else dict(t, E=t['E'][eig.weights[b] >= cut], V=t['V'][:, eig.weights[b] >= cut])
            for b, t in enumerate(trunc)]
    n_removed = sum(t['E'].size for t in trunc) - sum(t['E'].size for t in kept)
    assert n_removed >= 2
    ref = _chiloc_truncated_ref(beta, full, kept, pair_op, keys, num_wb)
    got = chiloc_ph_krylov(beta, trunc, pair_op, keys, num_wb, rtol=1e-12, cut_weight=cut)
    for key in keys:
        assert np.abs(got[key] - ref[key]).max() < 1e-10, key
    # a cutoff that removes all states
    one = [dict(t, E=t['E'][:2], V=t['V'][:, :2]) if b == 3 else dict(t, E=t['E'][:0], V=t['V'][:, :0])
           for b, t in enumerate(trunc)]
    with pytest.raises(RuntimeError, match="reduce it"):
        chiloc_ph_krylov(beta, one, pair_op, keys, num_wb, cut_weight=0.99)


@pytest.mark.parametrize("cplx", [False, True])
def test_chiloc_krylov_approximate_eigenvectors(cplx):
    """The projected equations are solved as they are, also if V are not exact eigenvectors"""
    beta, num_wb, k = 5.0, 3, 4
    full, trunc, pair_op, keys = _random_sectors(3, 3, cplx, k)
    rng = np.random.default_rng(0)
    approx = []
    for t in trunc:
        V = t['V'] + 1e-3 * rng.normal(size=t['V'].shape)
        approx.append(dict(t, V=np.linalg.qr(V)[0] if V.shape[1] > 0 else V))
    got = chiloc_ph_krylov(beta, approx, pair_op, keys, num_wb, rtol=1e-13, cut_weight=None)
    # reference: chi_CC with these V, plus the resolvent terms by dense solves
    eig = EigenSystem([t['E'] for t in approx], beta)
    quad = {(i, j): [t['V'].conj().T @ (pair_op(b, i, j) @ t['V']) for b, t in enumerate(approx)]
            for i, j in product([0, 3], repeat=2)}
    ref = chiloc_ph(eig, quad, keys, num_wb)
    om = 2 * np.pi * np.arange(num_wb) / beta
    for b, t in enumerate(approx):
        V, H = t['V'], t['H'].toarray()
        if V.shape[1] >= H.shape[0]:
            continue
        Q = np.eye(H.shape[0]) - V @ V.conj().T
        for n in range(V.shape[1]):
            w_n, E_n = eig.weights[b][n], t['E'][n]
            vec = {(i, j): Q @ (pair_op(b, i, j) @ V[:, n]) for i, j in product([0, 3], repeat=2)}
            for iw in range(num_wb):
                R = {sgn: np.linalg.inv(Q @ (H - (E_n - sgn * 1j * om[iw]) * np.eye(H.shape[0])) @ Q
                                        + np.eye(H.shape[0]) - Q) for sgn in (+1, -1)}
                for (p, q, r, s_) in keys:
                    ref[(p, q, r, s_)][iw] += w_n * (np.vdot(vec[(r, s_)], Q @ R[+1] @ vec[(p, q)])
                                                     + np.vdot(vec[(q, p)], Q @ R[-1] @ vec[(s_, r)]))
    for key in keys:
        assert np.abs(got[key] - ref[key]).max() < 1e-9, key


@pytest.mark.parametrize("method", ["auto", "krylov"])
def test_solver_chiloc_krylov(tmp_path, monkeypatch, method):
    """chi_loc from the solver with few computed eigenstates (no full diagonalization) at low T"""
    monkeypatch.chdir(tmp_path)
    beta, nwb = 20.0, 3
    sol = _make_solver(U=2.0, n_bath=2, beta=beta)
    # sectors of dimension > 10 by the sparse eigensolver (8 states), and too large for the
    # full diagonalization of the two-particle path (auto -> Krylov)
    params = {'n_bath': 2, 'fit_gtol': 1e-8, 'only_chiloc': True, 'dim_full_diag': 10, 'n_eigen': 8,
              'check_n_eigen': False, 'g2_max_block_dim': 10, 'chiloc_method': method}
    X, chi = sol.calc_Xloc_ph(None, "", 2, nwb, params)
    assert X is None
    assert "Krylov method" in open("stdout.log").read()
    s = _solve(np.load("h0.in.npy").real, np.load("umat.in.npy").real, beta)
    keys = ph_keys(2, True)
    ref = chiloc_ph(s['eig'], s['quad'], keys, nwb)
    # the computed states with a weight below chiloc_weight_threshold = 1e-6 are treated as empty
    for k in keys:
        assert np.abs(chi[k] - ref[k]).max() < 1e-6, k


def test_solver_chiloc_krylov_split_multiplet(tmp_path, monkeypatch):
    """n_eigen = 8 is not enough at beta = 5 (it splits a thermally relevant multiplet of the N = 3 sector)"""
    monkeypatch.chdir(tmp_path)
    sol = _make_solver(U=2.0, n_bath=2, beta=5.0)
    params = {'n_bath': 2, 'fit_gtol': 1e-8, 'only_chiloc': True, 'dim_full_diag': 10, 'n_eigen': 8,
              'check_n_eigen': False, 'chiloc_method': 'krylov'}
    with pytest.raises(RuntimeError):
        sol.calc_Xloc_ph(None, "", 2, 3, params)
    log = open("stdout.log").read()
    assert "Increase n_eigen" in log


def test_solver_chiloc_krylov_lanczos(tmp_path, monkeypatch):
    """The Lanczos eigensolver does not guarantee complete multiplets: rejected for the Krylov method"""
    monkeypatch.chdir(tmp_path)
    sol = _make_solver(U=2.0, n_bath=2, beta=20.0)
    params = {'n_bath': 2, 'fit_gtol': 1e-8, 'only_chiloc': True, 'dim_full_diag': 10, 'n_eigen': 8,
              'check_n_eigen': False, 'chiloc_method': 'krylov', 'eigen_solver': 'lanczos'}
    with pytest.raises(RuntimeError):
        sol.calc_Xloc_ph(None, "", 2, 3, params)
    assert "requires eigen_solver=eigsh" in open("stdout.log").read()
    # the Lehmann method (full diagonalization of the two-particle path) still works
    _, chi = sol.calc_Xloc_ph(None, "", 2, 3, dict(params, chiloc_method='lehmann'))
    assert set(chi) == set(ph_keys(2, True))


def test_blas_env(monkeypatch):
    from dcore.impurity_solvers.scipy_sparse import blas_env
    monkeypatch.delenv('OMP_NUM_THREADS', raising=False)
    n = int(blas_env()['OMP_NUM_THREADS'])
    assert 1 <= n <= 4
    assert blas_env(max_threads=1)['OMP_NUM_THREADS'] == '1'
    assert blas_env(omp_num_threads=3)['OMP_NUM_THREADS'] == '3'
    monkeypatch.setenv('OMP_NUM_THREADS', '7')
    assert blas_env()['OMP_NUM_THREADS'] == '7'
    assert blas_env(omp_num_threads=2)['OMP_NUM_THREADS'] == '2'
    with pytest.raises(ValueError):
        blas_env(omp_num_threads=0)


def test_g2_memory_estimate():
    from dcore.impurity_solvers.scipy_sparse_main import estimate_g2_memory
    dims = [1, 4, 6, 4, 1]
    est = estimate_g2_memory(dims, [1, 2, 3], 4, 8, 10, xloc_shape=(2, 4, 4), chiloc=True, max_elements=100)
    assert est['eigenvectors'] == (16 + 36 + 16) * 8
    assert est['diagonalization'] == 3 * 36 * 8
    assert est['operators'] == 4 * (4 * 6 + 6 * 4) * 8
    assert est['chi_loc operators'] == 16 * (16 + 36 + 16) * 8
    assert est['X_loc'] == 10 * 32 * 16
    # transformation, chunks, full-grid buffers, chi_loc kernel (max(max_elements, 36))
    assert est['temporary'] == 3 * 36 * 8 + 4 * 100 * 16 + 3 * 32 * 16 + 100 * 16
    assert est['stage: output'] == est['operators'] + est['chi_loc operators'] + 2 * est['X_loc']
    assert est['peak'] == est['in use'] + est['eigenvectors'] + max(
        est['stage: diagonalization'], est['stage: calculation'], est['stage: output'])
    # a large X_loc: the output stage (two copies) dominates
    big = estimate_g2_memory(dims, [1, 2, 3], 4, 8, 100, xloc_shape=(10, 100, 100), max_elements=100)
    assert big['peak'] == big['in use'] + big['eigenvectors'] + big['stage: output']
    # complex Hamiltonian: c and c^+ are stored separately
    assert estimate_g2_memory(dims, [1, 2, 3], 4, 16, 10)['operators'] == 2 * 4 * 48 * 16
    # no sector
    assert estimate_g2_memory(dims, [], 4, 8, 10)['eigenvectors'] == 0
    # the eigenvectors of the sectors diagonalized in the main step are already in memory
    part = estimate_g2_memory(dims, [1, 2, 3], 4, 8, 10, Ns_diag=[2])
    assert part['eigenvectors'] == 36 * 8 and part['diagonalization'] == 3 * 36 * 8
    # sparse sampling keeps more chunks at the same time
    assert estimate_g2_memory(dims, [1, 2, 3], 4, 8, 10, max_elements=100, chunk_arrays=12)['temporary'] \
        - estimate_g2_memory(dims, [1, 2, 3], 4, 8, 10, max_elements=100)['temporary'] == 8 * 100 * 16
    # chi_loc result and its output copy grow with the number of bosonic frequencies
    c1 = estimate_g2_memory(dims, [1, 2, 3], 4, 8, 10, chiloc=True, max_elements=100, chiloc_num_wb=1)
    c2 = estimate_g2_memory(dims, [1, 2, 3], 4, 8, 10, chiloc=True, max_elements=100, chiloc_num_wb=10 ** 5)
    assert c2['chi_loc'] == 10 * 10 ** 5 * 16
    assert c1['chi_loc'] == 10 * 16
    assert c2['stage: output'] == c2['operators'] + c2['chi_loc operators'] + 2 * c2['chi_loc']
    assert c2['peak'] == c2['in use'] + c2['eigenvectors'] + c2['stage: output']
    assert c2['stage: calculation'] - c1['stage: calculation'] == c2['chi_loc'] - c1['chi_loc']


def test_g2_memory_warning(capsys):
    """The warning compares the additional memory with the available memory"""
    from dcore.impurity_solvers.scipy_sparse_main import print_g2_memory
    gib = 1024 ** 3
    keys = ['eigenvectors', 'diagonalization', 'operators', 'chi_loc operators', 'X_loc', 'chi_loc', 'temporary']
    est = dict({k: 0 for k in keys}, **{'in use': 50 * gib, 'peak': 51 * gib})
    print_g2_memory(est, 10 * gib)          # 1 GiB more of 10 GiB available: no warning
    assert "WARNING" not in capsys.readouterr().err
    print_g2_memory(dict(est, peak=58 * gib), 10 * gib)      # exactly 80%: no warning
    assert "WARNING" not in capsys.readouterr().err
    print_g2_memory(dict(est, peak=59 * gib), 10 * gib)
    assert "WARNING" in capsys.readouterr().err
    print_g2_memory(dict(est, peak=59 * gib), None)
    assert "WARNING" not in capsys.readouterr().err


def test_g2_progress(capsys):
    """Progress and remaining time of X_loc"""
    s = _solve(*(_anderson(2.0, -1.0, [0.5], [0.3])), beta=5.0)
    keys = ph_keys(2, True)
    xloc_ph_box(s['eig'], s['cdag'], s['c'], keys, 2, 1, progress=True)
    out = capsys.readouterr().out
    assert "X_loc components: {}/{} done".format(len(keys), len(keys)) in out
    assert "remaining about" in out
