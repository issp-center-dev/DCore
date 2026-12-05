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
    xloc_ph, xloc_ph_box, chiloc_ph, ph_keys, ph_frequencies_box)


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
    np.random.seed(0)   # the bath fitting starts from random numbers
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
    np.random.seed(0)   # the bath fitting starts from random numbers
    X2, chi2 = sol.calc_Xloc_ph(None, "", nwf, nwb, dict(params, only_chiloc=True))
    assert X2 is None
    h0_2 = np.load("h0.in.npy").real
    if np.allclose(h0_2, h0_full):   # bath fitting may differ slightly between runs
        for k in keys:
            assert np.abs(chi2[k] - chi_ref[k]).max() < 1e-9

    # old calling convention (only_chiloc as the 6th positional argument)
    np.random.seed(0)   # the bath fitting starts from random numbers
    X4, chi4 = sol.calc_Xloc_ph(None, "", nwf, nwb, params, True)
    assert X4 is None and set(chi4) == set(keys)

    # chi_loc not requested ([bse] save_chiloc = False)
    np.random.seed(0)   # the bath fitting starts from random numbers
    X3, chi3 = sol.calc_Xloc_ph(None, "", nwf, nwb, dict(params, save_chiloc='False'))
    assert chi3 is None and set(X3) == set(keys)

    # sparse sampling: (wf1, wf2, wb) indexed by odd/even integers
    rng = np.random.default_rng(1)
    wb = 2 * rng.integers(0, nwb, size=20)
    wf1 = 2 * rng.integers(-nwf, nwf, size=20) + 1
    wf2 = 2 * rng.integers(-nwf, nwf, size=20) + 1
    np.random.seed(0)   # the bath fitting starts from random numbers
    Xs, chis = sol.calc_Xloc_ph_sparse(None, "", (wf1, wf2, wb), nwb, params)
    h0_3 = np.load("h0.in.npy").real
    s3 = _solve(h0_3, umat, beta)
    Xs_ref = xloc_ph(s3['eig'], s3['cdag'], s3['c'], keys, wb // 2, wf1 // 2, wf2 // 2)
    for k in keys:
        assert Xs[k].shape == (20,)
        assert np.abs(Xs[k] - Xs_ref[k]).max() < 1e-9

    # the same points in the form of dcore_bse: rows (wb, wf1, wf2) in Matsubara indices
    freqs_bse = np.array([wb // 2, wf1 // 2, wf2 // 2]).T
    np.random.seed(0)   # the bath fitting starts from random numbers
    Xb, chib = sol.calc_Xloc_ph_sparse(None, "", freqs_bse, nwb, dict(params, save_chiloc='False'))
    assert chib is None
    if np.allclose(np.load("h0.in.npy").real, h0_3):   # bath fitting may differ slightly between runs
        for k in keys:
            assert np.abs(Xb[k] - Xs_ref[k]).max() < 1e-9
    np.random.seed(0)   # the bath fitting starts from random numbers
    Xn, chin = sol.calc_Xloc_ph_sparse(None, "", freqs_bse, nwb,
                                       dict(params, only_chiloc=True, save_chiloc='False'))
    assert Xn is None and set(chin) == set(keys)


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
