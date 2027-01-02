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
Two-particle Green's functions from exact diagonalization (Lehmann representation).

Conventions (see note/bse.tex)
------------------------------
Fermionic Matsubara frequencies are represented by odd integers m, i.e.,
nu = pi * m / beta, bosonic ones by even integers.

The generic object computed by :func:`four_point_gf` is

    F(m1, m2, m3) = int_0^beta dtau1 dtau2 dtau3
                    < T A1(tau1) A2(tau2) A3(tau3) A4(0) >
                    exp(i pi/beta (m1 tau1 + m2 tau2 + m3 tau3)),

where A1, ..., A4 are fermionic operators (creation or annihilation).

The local generalized susceptibility in the particle-hole channel is

    X_{pqrs}(nu, nu', Omega)
      = beta^{-2} int dtau1..dtau4 < T c^+_p(tau1) c_q(tau2) c^+_s(tau4) c_r(tau3) >
        exp(i nu tau21 + i nu' tau34 + i Omega tau24)
      = beta^{-1} F[A1=c^+_p, A2=c_q, A3=c^+_s, A4=c_r](-nu, nu+Omega, -nu'-Omega),

which includes the disconnected part
    delta_{Omega,0} G_{qp}(nu) G_{rs}(nu') - delta_{nu,nu'} G_{qs}(nu+Omega) G_{rp}(nu).

Algorithm
---------
For a fixed time ordering (permutation P of A1, A2, A3; A4 sits at tau=0) and
fixed eigenstates a, b, c, d (in the order of the operator string), the ordered
time integral equals a divided difference of exp(beta t) over the four nodes

    x_0 = 0, x_1 = E_a - E_b + i nu_P1, x_2 = E_a - E_c + i(nu_P1 + nu_P2),
    x_3 = E_a - E_d + i(nu_P1 + nu_P2 + nu_P3).

Only the "diagonal" node pairs (x_0, x_2) and (x_1, x_3) can coincide, which
happens when the corresponding bosonic frequency vanishes and the energies are
degenerate; this gives the anomalous (beta-proportional) terms.  The divided
difference is evaluated as the sum of two pair contributions, each of which is
written in a form that is regular when the pair coincides,

    T_k + T_l = s w_k [ E1 * S1^l S2^l - S1^l S2^{kl} - S1^{kl} S2^k ],

where (k, l) is the pair (k has the lower energy), m1, m2 are the two other
nodes, w_k is the Boltzmann weight of the state at node k, s = +1 (pair 0-2) or
-1 (pair 1-3), E1 = expm1(-beta (E_l - E_k)) / (x_l - x_k) (-> beta at the
coincidence), and S^k, S^l, S^{kl} are 1/(x_k - x_m), 1/(x_l - x_m),
1/((x_k - x_m)(x_l - x_m)) summed over the outer state m with the matrix
elements.  No tolerance is needed to detect the anomalous terms: the formula is
exact for any energy difference.  Since every term carries the weight w_k of a
pair state, pairs in which both states are thermally negligible are skipped.
"""

import sys

import numpy as np
from itertools import permutations


# --------------------------------------------------------------------------
# Data structures

class _Progress(object):
    """Print the progress and the estimated remaining time about every 10% of n items"""

    def __init__(self, label, n, enabled=True):
        import time
        self._time = time.monotonic
        self.label, self.n, self.done, self.enabled = label, n, 0, enabled and n > 0
        self.t0 = self._time()
        self.step = max(1, n // 10)

    def update(self):
        self.done += 1
        if not self.enabled or (self.done % self.step != 0 and self.done != self.n):
            return
        elapsed = self._time() - self.t0
        remaining = elapsed / self.done * (self.n - self.done)
        print("  {}: {}/{} done, elapsed {:.1f} s, remaining about {:.1f} s".format(
            self.label, self.done, self.n, elapsed, remaining), flush=True)


class BlockOperator(object):
    """
    Operator that maps each block to at most one block.

    mats[b_from] = (b_to, dense matrix of shape (dim[b_to], dim[b_from]))
    """

    def __init__(self, mats=None):
        self.mats = {} if mats is None else dict(mats)

    def __getitem__(self, b_from):
        return self.mats.get(b_from, None)

    def dagger(self):
        out = {}
        for b_from, (b_to, m) in self.mats.items():
            out[b_to] = (b_from, m.conj().T)
        return BlockOperator(out)


class EigenSystem(object):
    """
    Eigen-energies in blocks and their Boltzmann weights.

    energies : list of 1D arrays (one per block)
    """

    def __init__(self, energies, beta):
        self.beta = float(beta)
        self.energies = [np.asarray(e, dtype=float) for e in energies]
        self.n_blocks = len(self.energies)
        e_all = np.concatenate([e for e in self.energies if e.size > 0])
        self.e0 = e_all.min()
        z = np.sum(np.exp(-self.beta * (e_all - self.e0)))
        self.weights = [np.exp(-self.beta * (e - self.e0)) / z for e in self.energies]
        self.dims = [e.size for e in self.energies]


def phi1(y):
    """expm1(y) / y, regular at y = 0 (y real)"""
    y = np.asarray(y, dtype=float)
    out = np.ones_like(y)
    nz = y != 0
    out[nz] = np.expm1(y[nz]) / y[nz]
    return out


def _perm_sign(p):
    p = list(p)
    sign = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                sign = -sign
    return sign


# --------------------------------------------------------------------------
# Pair contribution

class _PairME(object):
    """
    Products of the two matrix elements adjacent to an outer node m, for pairs (i, j):
        M[p, m] = Lmat[i_p, m] * Rmat[m, j_p]
    Only the rows of selected pairs are formed (no dense (n_i, n_j, n_m) array).
    """

    def __init__(self, Lmat, Rmat):
        self.Lmat = Lmat
        self.Rmat = Rmat
        self.n_m = Lmat.shape[1]

    def rows(self, ii, jj):
        return self.Lmat[ii, :] * self.Rmat[:, jj].T


def _hot_pairs(w_i, w_j, weight_threshold):
    """Index pairs (i, j) such that max(w_i, w_j) > weight_threshold"""
    return np.nonzero((w_i > weight_threshold)[:, None] | (w_j > weight_threshold)[None, :])


def _pair_contribution(beta, sign_pair, E_i, E_j, w_i, w_j, E_m1, E_m2, M1, M2,
                       Om, node_i, node_j, node_m1, node_m2,
                       weight_threshold, pf_threshold, max_elements, pairs=None):
    """
    Sum over (state at node_i, state at node_j) pairs of
        sign_pair * w_k * [E1 S1^l S2^l - S1^l S2^{kl} - S1^{kl} S2^k]

    Parameters
    ----------
    E_i, E_j, E_m1, E_m2 : energies of states at the nodes (shifted so that min E = 0 is not required)
    w_i, w_j : Boltzmann weights of states at node_i and node_j (normalized)
    M1 : _PairME, products of the two matrix elements adjacent to the outer node m1
    M2 : _PairME, same for m2
    Om : (4, n_grid) integer partial sums of Matsubara indices at each node (Om[0] = 0)
    pairs : optional (pi_idx, pj_idx) to restrict the pairs (weight_threshold is then ignored)
    """
    n_grid = Om.shape[1]
    result = np.zeros(n_grid, dtype=complex)
    pib = np.pi / beta

    if pairs is None:
        pi_idx, pj_idx = _hot_pairs(w_i, w_j, weight_threshold)
    else:
        pi_idx, pj_idx = pairs
    if pi_idx.size == 0 or n_grid == 0:
        return result

    # Bound the temporaries of a single pair, (n_m, n_grid), by splitting the grid
    g_chunk = max(1, int(max_elements // max(M1.n_m, M2.n_m, 1)))
    if n_grid > g_chunk:
        for gs in range(0, n_grid, g_chunk):
            ge = min(gs + g_chunk, n_grid)
            result[gs:ge] = _pair_contribution(
                beta, sign_pair, E_i, E_j, w_i, w_j, E_m1, E_m2, M1, M2,
                Om[:, gs:ge], node_i, node_j, node_m1, node_m2,
                weight_threshold, pf_threshold, max_elements, pairs=(pi_idx, pj_idx))
        return result

    # k is the node of the pair with the lower energy
    i_is_k = E_i[pi_idx] <= E_j[pj_idx]

    for group_i_is_k in (True, False):
        sel = (i_is_k == group_i_is_k)
        if not np.any(sel):
            continue
        ii = pi_idx[sel]
        jj = pj_idx[sel]
        if group_i_is_k:
            node_k, node_l = node_i, node_j
            Ek, El, wk = E_i[ii], E_j[jj], w_i[ii]
        else:
            node_k, node_l = node_j, node_i
            Ek, El, wk = E_j[jj], E_i[ii], w_j[jj]

        # frequency combos (integers) on the grid
        #   x_u - x_v = E_v - E_u + i pi/beta (Om_u - Om_v)
        f_k1 = Om[node_k] - Om[node_m1]
        f_l1 = Om[node_l] - Om[node_m1]
        f_k2 = Om[node_k] - Om[node_m2]
        f_l2 = Om[node_l] - Om[node_m2]
        f_lk = Om[node_l] - Om[node_k]   # bosonic

        uniq = {}
        inv = {}
        for key, f in (('k1', f_k1), ('l1', f_l1), ('k2', f_k2), ('l2', f_l2)):
            uniq[key], inv[key] = np.unique(f, return_inverse=True)
        bos_zero = (f_lk == 0)

        n_pair = ii.size
        n_uniq = max(u.size for u in uniq.values())
        chunk = max(1, int(min(max_elements // max(n_grid, 1),
                               max_elements // max(max(M1.n_m, M2.n_m) * n_uniq, 1))))
        for start in range(0, n_pair, chunk):
            sl = slice(start, min(start + chunk, n_pair))
            Ek_c, El_c, wk_c = Ek[sl], El[sl], wk[sl]
            M1_c = M1.rows(ii[sl], jj[sl])   # (p, n_m1)
            M2_c = M2.rows(ii[sl], jj[sl])   # (p, n_m2)

            def s_unique(M, E_m, E_ref, z_int):
                # sum_m M[p, m] / (E_m - E_ref[p] + i pi/beta z)
                den = E_m[None, :, None] - E_ref[:, None, None] + 1j * pib * z_int[None, None, :]
                return np.einsum('pm,pmf->pf', M, 1.0 / den)

            S1k = s_unique(M1_c, E_m1, Ek_c, uniq['k1'])[:, inv['k1']]
            S1l = s_unique(M1_c, E_m1, El_c, uniq['l1'])[:, inv['l1']]
            S2k = s_unique(M2_c, E_m2, Ek_c, uniq['k2'])[:, inv['k2']]
            S2l = s_unique(M2_c, E_m2, El_c, uniq['l2'])[:, inv['l2']]

            # d = x_l - x_k = E_k - E_l + i pi/beta (Om_l - Om_k)
            delta = El_c - Ek_c   # >= 0
            d = -delta[:, None] + 1j * pib * f_lk[None, :]

            # E1 = expm1(-beta delta) / d  (-> beta at coincidence)
            E1 = np.empty_like(d)
            nz = ~bos_zero
            E1[:, nz] = np.expm1(-beta * delta)[:, None] / d[:, nz]
            E1[:, bos_zero] = (beta * phi1(-beta * delta))[:, None]

            # S^{kl} = (S^k - S^l) / d  except for nearly coinciding nodes
            near = (delta < pf_threshold)[:, None] & bos_zero[None, :]
            d_safe = np.where(near, 1.0, d)
            S1kl = (S1k - S1l) / d_safe
            S2kl = (S2k - S2l) / d_safe
            if np.any(near):
                p_near = np.nonzero(delta < pf_threshold)[0]
                g_near = np.nonzero(bos_zero)[0]
                for M, E_m, f_k, Skl in ((M1_c, E_m1, f_k1, S1kl), (M2_c, E_m2, f_k2, S2kl)):
                    zu, zinv = np.unique(f_k[g_near], return_inverse=True)
                    den_k = E_m[None, :, None] - Ek_c[p_near, None, None] + 1j * pib * zu[None, None, :]
                    den_l = E_m[None, :, None] - El_c[p_near, None, None] + 1j * pib * zu[None, None, :]
                    val = np.einsum('pm,pmf->pf', M[p_near], 1.0 / (den_k * den_l))
                    Skl[np.ix_(p_near, g_near)] = val[:, zinv]

            val = E1 * S1l * S2l - S1l * S2kl - S1kl * S2k
            result += sign_pair * np.einsum('p,pg->g', wk_c, val)

    return result


# --------------------------------------------------------------------------
# Pair contribution on a box grid (fast path)

def _box_contribution(beta, sign_pair, E_i, E_j, w_i, w_j, E_m1, E_m2, M1, M2,
                      L, node_i, node_j, node_m1, node_m2, m_var, m_om,
                      weight_threshold, pf_threshold, max_elements):
    """
    Same as _pair_contribution, but on a box grid (Omega, nu, nu') where the
    Matsubara index of each node is a linear form L[node] = (c_nu, c_nup, c_Om)
    of the integers (m_nu, m_nup, m_Om).

    Away from coinciding nodes, the pair contribution reduces to
        sign_pair [w_j S1^j S2^j - w_i S1^i S2^i] / (x_j - x_i),
    where every S factor depends on either nu or nu' only (for fixed Omega).
    The sums over pairs are then evaluated by matrix products.  The remaining
    points (bosonic combo of the pair = 0 and |E_i - E_j| < pf_threshold) are
    computed by _pair_contribution.

    Returns
    -------
    complex array of shape (n_Om, n_nu, n_nup)
    """
    n_om = m_om.size
    n_var = (m_var[0].size, m_var[1].size)
    result = np.zeros((n_om, n_var[0], n_var[1]), dtype=complex)
    pib = np.pi / beta

    # Bound the temporaries of a single pair, (n_m, n_Om * n_var), by splitting Omega
    n_m_max = max(M1.n_m, M2.n_m, 8)
    om_chunk = max(1, int(max_elements // max(n_m_max * max(n_var), 1)))
    if n_om > om_chunk:
        for os_ in range(0, n_om, om_chunk):
            oe = min(os_ + om_chunk, n_om)
            result[os_:oe] = _box_contribution(
                beta, sign_pair, E_i, E_j, w_i, w_j, E_m1, E_m2, M1, M2,
                L, node_i, node_j, node_m1, node_m2, m_var, m_om[os_:oe],
                weight_threshold, pf_threshold, max_elements)
        return result
    # ... and, if one Omega is still too large, the fermionic axes
    v_chunk = max(1, int(max_elements // n_m_max))
    if max(n_var) > v_chunk:
        for a0 in range(0, n_var[0], v_chunk):
            a1 = min(a0 + v_chunk, n_var[0])
            for b0 in range(0, n_var[1], v_chunk):
                b1 = min(b0 + v_chunk, n_var[1])
                result[:, a0:a1, b0:b1] = _box_contribution(
                    beta, sign_pair, E_i, E_j, w_i, w_j, E_m1, E_m2, M1, M2,
                    L, node_i, node_j, node_m1, node_m2, (m_var[0][a0:a1], m_var[1][b0:b1]), m_om,
                    weight_threshold, pf_threshold, max_elements)
        return result

    pi_all, pj_all = _hot_pairs(w_i, w_j, weight_threshold)
    n_pair_all = pi_all.size
    if n_pair_all == 0:
        return result
    # bound the size of temporary arrays: (pairs, n_om, n_var), (pairs, n_m, n_z), (pairs, n_h)
    n_z = n_om * max(n_var)
    n_h = n_om * (n_var[0] + n_var[1])
    chunk = max(1, int(max_elements // max(n_z * max(M1.n_m, M2.n_m, 8), n_h, 1)))
    for start in range(0, n_pair_all, chunk):
        pi_idx = pi_all[start:start + chunk]
        pj_idx = pj_all[start:start + chunk]
        _box_chunk(result, beta, sign_pair, E_i, E_j, w_i, w_j, E_m1, E_m2, M1, M2,
                   L, node_i, node_j, node_m1, node_m2, m_var, m_om,
                   weight_threshold, pf_threshold, max_elements, pi_idx, pj_idx)

    return result


def _box_chunk(result, beta, sign_pair, E_i, E_j, w_i, w_j, E_m1, E_m2, M1, M2,
               L, node_i, node_j, node_m1, node_m2, m_var, m_om,
               weight_threshold, pf_threshold, max_elements, pi_idx, pj_idx):
    """Add the contribution of the pairs (pi_idx, pj_idx) to result (see _box_contribution)."""
    n_om = m_om.size
    n_var = (m_var[0].size, m_var[1].size)
    pib = np.pi / beta
    Ei, Ej = E_i[pi_idx], E_j[pj_idx]
    wi, wj = w_i[pi_idx], w_j[pj_idx]
    M1p = M1.rows(pi_idx, pj_idx)
    M2p = M2.rows(pi_idx, pj_idx)
    near = np.abs(Ei - Ej) < pf_threshold

    def form(u, v):
        return L[u] - L[v]

    def s_factor(M, E_m, ref_idx, E_ref_all, f):
        # sum_m M[p, m] / (E_m - E_ref[p] + i pi/beta (c m_var + c_Om m_Om))
        # E_ref[p] = E_ref_all[ref_idx[p]]: the kernel is built once per reference state.
        c_nu, c_nup, c_om = f
        if c_nu != 0:
            assert c_nup == 0 and abs(c_nu) == 1
            var, c = 0, c_nu
        else:
            assert abs(c_nup) == 1
            var, c = 1, c_nup
        z = c * m_var[var][None, :] + c_om * m_om[:, None]   # (n_om, n_var)
        zu, zinv = np.unique(z, return_inverse=True)
        Su = np.empty((M.shape[0], zu.size), dtype=complex)
        order = np.argsort(ref_idx, kind='stable')
        refs, starts = np.unique(ref_idx[order], return_index=True)
        ends = np.append(starts[1:], order.size)
        kernel = 1.0 / (E_m[None, :, None] - E_ref_all[refs][:, None, None] + 1j * pib * zu[None, None, :])
        for r in range(refs.size):
            rows = order[starts[r]:ends[r]]
            Su[rows] = M[rows] @ kernel[r]
        return var, Su[:, zinv.reshape(z.shape)]   # (p, n_om, n_var)

    # d = x_j - x_i = E_i - E_j + i pi/beta h,  h = form(j, i) (bosonic)
    h_nu, h_nup, h_om = form(node_j, node_i)
    if h_nu == 0 and h_nup == 0:
        diag = False
        h_t = h_om * m_om                                      # (n_om,)
        d = (Ei - Ej)[:, None] + 1j * pib * h_t[None, :]
        bad = near[:, None] & (h_t[None, :] == 0)
        invd = 1.0 / np.where(bad, 1.0, d)
        invd[bad] = 0.0                                        # (p, n_om)
        zero_mask = np.broadcast_to((h_t == 0)[:, None, None], result.shape)
    else:
        diag = True
        h = (h_nu * m_var[0][None, :, None] + h_nup * m_var[1][None, None, :]
             + h_om * m_om[:, None, None])                     # (n_om, n_nu, n_nup)
        hu, hinv = np.unique(h, return_inverse=True)
        hinv = hinv.reshape(h.shape)
        d = (Ei - Ej)[:, None] + 1j * pib * hu[None, :]
        bad = near[:, None] & (hu[None, :] == 0)
        invd = 1.0 / np.where(bad, 1.0, d)
        invd[bad] = 0.0                                        # (p, n_h)
        zero_mask = (h == 0)

    products = []
    for u, idx_u, E_all, w_u, sgn in ((node_j, pj_idx, E_j, wj, +1.0), (node_i, pi_idx, E_i, wi, -1.0)):
        vA, A = s_factor(M1p, E_m1, idx_u, E_all, form(u, node_m1))
        vB, B = s_factor(M2p, E_m2, idx_u, E_all, form(u, node_m2))
        products.append((vA, A, vB, B, sign_pair * sgn * w_u))

    for t in range(n_om):
        res_t = result[t]
        for vA, A, vB, B, coef in products:
            At, Bt = A[:, t, :], B[:, t, :]
            if not diag:
                c = coef * invd[:, t]
                if vA != vB:
                    if vA == 0:
                        res_t += (At * c[:, None]).T @ Bt
                    else:
                        res_t += (Bt * c[:, None]).T @ At
                else:
                    v = np.einsum('p,pi,pi->i', c, At, Bt)
                    if vA == 0:
                        res_t += v[:, None]
                    else:
                        res_t += v[None, :]
            else:
                Dh = coef[:, None] * invd                      # (p, n_h)
                hid = hinv[t]                                  # (n_nu, n_nup)
                if vA == vB:
                    G = (At * Bt).T @ Dh                       # (n_var, n_h)
                    if vA == 0:
                        res_t += np.take_along_axis(G, hid, axis=1)
                    else:
                        res_t += np.take_along_axis(G, hid.T, axis=1).T
                else:
                    Anu, Bnup = (At, Bt) if vA == 0 else (Bt, At)
                    for i in range(n_var[0]):
                        res_t[i, :] += np.einsum('p,pj,pj->j', Anu[:, i], Bnup, Dh[:, hid[i, :]])

    # coinciding nodes: near pairs at h == 0
    if np.any(near) and np.any(zero_mask):
        t_idx, i_idx, j_idx = np.nonzero(zero_mask)
        mvec = np.array([m_var[0][i_idx], m_var[1][j_idx], m_om[t_idx]])   # (3, n_pts)
        Om = np.array([L[n] @ mvec for n in range(4)])
        corr = _pair_contribution(beta, sign_pair, E_i, E_j, w_i, w_j, E_m1, E_m2, M1, M2,
                                  Om, node_i, node_j, node_m1, node_m2,
                                  weight_threshold, pf_threshold, max_elements,
                                  pairs=(pi_idx[near], pj_idx[near]))
        result[t_idx, i_idx, j_idx] += corr

    return result


# --------------------------------------------------------------------------
# Four-point function

def _block_cycles(eig, ops, perm):
    """
    Yield block cycles a --A4--> d --O3--> c --O2--> b --O1--> a for the permutation perm,
    with the dense matrices O1m[a, b], O2m[b, c], O3m[c, d], A4m[d, a].
    """
    A4 = ops[3]
    O1, O2, O3 = ops[perm[0]], ops[perm[1]], ops[perm[2]]
    for Ba in range(eig.n_blocks):
        r = A4[Ba]
        if r is None:
            continue
        Bd, A4m = r
        r = O3[Bd]
        if r is None:
            continue
        Bc, O3m = r
        r = O2[Bc]
        if r is None:
            continue
        Bb, O2m = r
        r = O1[Bb]
        if r is None or r[0] != Ba:
            continue
        yield Ba, Bb, Bc, Bd, r[1], O2m, O3m, A4m


def four_point_gf_box(eig, ops, forms, m_nu, m_nup, m_om,
                      weight_threshold=1e-10, pf_threshold=1e-4, max_elements=4000000):
    """
    Same as four_point_gf, but on a box grid.  The Matsubara index of the
    operator A_n (n=1,2,3) at a grid point is
        m_n = forms[n-1] . (m_nu, m_nup, m_Om),
    where forms[n-1] is an integer 3-vector such that m_n depends on exactly
    one of m_nu or m_nup with coefficient +-1.

    Returns
    -------
    F : complex array of shape (len(m_om), len(m_nu), len(m_nup))
    """
    forms = np.asarray(forms, dtype=np.int64)
    m_nu = np.asarray(m_nu, dtype=np.int64)
    m_nup = np.asarray(m_nup, dtype=np.int64)
    m_om = np.asarray(m_om, dtype=np.int64)
    beta = eig.beta
    E = [e - eig.e0 for e in eig.energies]
    W = eig.weights
    result = np.zeros((m_om.size, m_nu.size, m_nup.size), dtype=complex)
    m_var = (m_nu, m_nup)
    for perm in permutations(range(3)):
        sgn = _perm_sign(perm)
        f = forms[list(perm), :]
        L = np.array([np.zeros(3, dtype=np.int64), f[0], f[0] + f[1], f[0] + f[1] + f[2]])
        for Ba, Bb, Bc, Bd, O1m, O2m, O3m, A4m in _block_cycles(eig, ops, perm):
            M_b = _PairME(O1m, O2m)          # [a, c; b] = O1[a, b] O2[b, c]
            M_d = _PairME(A4m.T, O3m.T)      # [a, c; d] = O3[c, d] A4[d, a]
            result += sgn * _box_contribution(
                beta, +1, E[Ba], E[Bc], W[Ba], W[Bc], E[Bb], E[Bd], M_b, M_d,
                L, 0, 2, 1, 3, m_var, m_om, weight_threshold, pf_threshold, max_elements)
            M_a = _PairME(O1m.T, A4m.T)      # [b, d; a] = A4[d, a] O1[a, b]
            M_c = _PairME(O2m, O3m)          # [b, d; c] = O2[b, c] O3[c, d]
            result += sgn * _box_contribution(
                beta, -1, E[Bb], E[Bd], W[Bb], W[Bd], E[Ba], E[Bc], M_a, M_c,
                L, 1, 3, 0, 2, m_var, m_om, weight_threshold, pf_threshold, max_elements)
    return result


def four_point_gf(eig, ops, freqs, weight_threshold=1e-10, pf_threshold=1e-4, max_elements=4000000):
    """
    Compute
        F(m1, m2, m3) = int_0^beta dtau1 dtau2 dtau3 < T A1(tau1) A2(tau2) A3(tau3) A4(0) >
                        exp(i pi/beta (m1 tau1 + m2 tau2 + m3 tau3))

    Parameters
    ----------
    eig : EigenSystem
    ops : list of four BlockOperator in the eigenbasis (A1, A2, A3, A4), each fermionic
    freqs : integer array of shape (3, n_grid), odd integers m1, m2, m3
    weight_threshold : float
        Pairs of states whose Boltzmann weights are both below this value are skipped.
    pf_threshold : float
        Energy below which the partial-fraction formula is replaced by a direct sum
        at coinciding bosonic frequencies (numerical stability).
    max_elements : int
        Approximate upper bound of the number of elements of temporary arrays
        (pairs x intermediate states x frequencies). The pairs and the frequencies
        are processed in chunks; the bound cannot be smaller than the dimension
        of one sector (at most g2_max_block_dim in the solver).

    Returns
    -------
    F : complex array of shape (n_grid,)
    """
    freqs = np.asarray(freqs, dtype=np.int64)
    assert freqs.ndim == 2 and freqs.shape[0] == 3
    assert np.all(freqs % 2 != 0), "fermionic frequencies must be odd integers"
    n_grid = freqs.shape[1]
    beta = eig.beta
    E = [e - eig.e0 for e in eig.energies]
    W = eig.weights

    result = np.zeros(n_grid, dtype=complex)
    for perm in permutations(range(3)):
        sgn = _perm_sign(perm)
        m = freqs[list(perm), :]
        Om = np.zeros((4, n_grid), dtype=np.int64)
        Om[1] = m[0]
        Om[2] = m[0] + m[1]
        Om[3] = m[0] + m[1] + m[2]

        for Ba, Bb, Bc, Bd, O1m, O2m, O3m, A4m in _block_cycles(eig, ops, perm):
            # pair (a, c), outer (b, d)
            M_b = _PairME(O1m, O2m)          # [a, c; b] = O1[a, b] O2[b, c]
            M_d = _PairME(A4m.T, O3m.T)      # [a, c; d] = O3[c, d] A4[d, a]
            result += sgn * _pair_contribution(
                beta, +1, E[Ba], E[Bc], W[Ba], W[Bc], E[Bb], E[Bd], M_b, M_d,
                Om, 0, 2, 1, 3, weight_threshold, pf_threshold, max_elements)

            # pair (b, d), outer (a, c)
            M_a = _PairME(O1m.T, A4m.T)      # [b, d; a] = A4[d, a] O1[a, b]
            M_c = _PairME(O2m, O3m)          # [b, d; c] = O2[b, c] O3[c, d]
            result += sgn * _pair_contribution(
                beta, -1, E[Bb], E[Bd], W[Bb], W[Bd], E[Ba], E[Bc], M_a, M_c,
                Om, 1, 3, 0, 2, weight_threshold, pf_threshold, max_elements)

    return result


def ph_frequencies_box(num_wf, num_wb):
    """
    Box sampling in the convention of SolverBase.calc_Xloc_ph:
    data[wb, if1, if2], wb in [0, num_wb), wf1 = if1 - num_wf, wf2 = if2 - num_wf.

    Returns (wb, wf1, wf2) as flattened integer arrays (Matsubara indices).
    """
    wb, wf1, wf2 = np.meshgrid(np.arange(num_wb), np.arange(-num_wf, num_wf),
                               np.arange(-num_wf, num_wf), indexing='ij')
    return wb.ravel(), wf1.ravel(), wf2.ravel()


def xloc_ph(eig, cdag, c, keys, wb, wf1, wf2, **kwargs):
    """
    Local generalized susceptibility in the p-h channel (disconnected part included)

        X_{pqrs}(nu, nu', Omega) = < c^+_p ; c_q ; c^+_s ; c_r >
        (definition: note/bse.tex, Eq. (1), (2))

    Parameters
    ----------
    eig : EigenSystem
    cdag, c : list of BlockOperator (creation/annihilation operators of impurity flavors)
    keys : list of (p, q, r, s)
    wb, wf1, wf2 : integer arrays (Matsubara indices): Omega = 2 pi wb / beta,
                   nu = (2 wf1 + 1) pi / beta, nu' = (2 wf2 + 1) pi / beta

    Returns
    -------
    dict : key -> complex array of the same shape as wb
    """
    wb = np.asarray(wb)
    shape = wb.shape
    wb = wb.ravel()
    m_nu = 2 * np.asarray(wf1).ravel() + 1
    m_nup = 2 * np.asarray(wf2).ravel() + 1
    m_om = 2 * wb
    freqs = np.array([-m_nu, m_nu + m_om, -m_nup - m_om])
    progress = _Progress("X_loc components", len(keys), kwargs.pop('progress', False))
    out = {}
    for (p, q, r, s) in keys:
        F = four_point_gf(eig, [cdag[p], c[q], cdag[s], c[r]], freqs, **kwargs)
        out[(p, q, r, s)] = (F / eig.beta).reshape(shape)
        progress.update()
    return out


def xloc_ph_box(eig, cdag, c, keys, num_wf, num_wb, **kwargs):
    """
    Same as xloc_ph on the box grid of SolverBase.calc_Xloc_ph (fast path).

    Returns
    -------
    dict : key -> complex array of shape (num_wb, 2*num_wf, 2*num_wf)
           [wb, if1, if2] with wf1 = if1 - num_wf, wf2 = if2 - num_wf
    """
    m_nu = 2 * np.arange(-num_wf, num_wf) + 1
    m_om = 2 * np.arange(num_wb)
    # A1 = c^+_p: -nu,  A2 = c_q: nu + Omega,  A3 = c^+_s: -nu' - Omega,  A4 = c_r
    forms = [(-1, 0, 0), (1, 0, 1), (0, -1, -1)]
    progress = _Progress("X_loc components", len(keys), kwargs.pop('progress', False))
    out = {}
    for (p, q, r, s) in keys:
        F = four_point_gf_box(eig, [cdag[p], c[q], cdag[s], c[r]], forms, m_nu, m_nu, m_om, **kwargs)
        out[(p, q, r, s)] = F / eig.beta
        progress.update()
    return out


def chiloc_ph(eig, quad, keys, num_wb, max_elements=4000000):
    """
    Local susceptibility (connected part)

        chi_{pqrs}(Omega) = int_0^beta dtau e^{i Omega tau} < T c^+_p c_q(tau) c^+_s c_r(0) >
                            - beta < c^+_p c_q > < c^+_s c_r >

    Parameters
    ----------
    quad : dict (i, j) -> list of dense matrices (per block) of c^+_i c_j in the eigenbasis
    keys : list of (p, q, r, s)
    max_elements : int
        Approximate upper bound of the number of elements of temporary arrays
        (the kernel is built for chunks of frequencies)

    Returns
    -------
    dict : key -> complex array of shape (num_wb,)
    """
    beta = eig.beta
    E = [e - eig.e0 for e in eig.energies]
    W = eig.weights
    om = 2 * np.pi * np.arange(num_wb) / beta

    def expval(A):
        return sum(np.einsum('m,mm->', W[b], A[b]) for b in range(eig.n_blocks))

    out = {key: np.zeros(num_wb, dtype=complex) for key in keys}
    if num_wb == 0:
        return out

    # kernel per block: K[m, n, w] = (w_n - w_m) / (i Om + E_m - E_n),
    # built for chunks of frequencies to bound the memory to about max_elements
    for b in range(eig.n_blocks):
        Em, En = E[b][:, None], E[b][None, :]
        wm, wn = W[b][:, None], W[b][None, :]
        dim2 = E[b].size ** 2
        if dim2 == 0:
            continue
        w_chunk = max(1, int(max_elements // dim2))
        for ws in range(0, num_wb, w_chunk):
            we = min(ws + w_chunk, num_wb)
            K = np.empty((E[b].size, E[b].size, we - ws), dtype=complex)
            for iw in range(ws, we):
                if iw == 0:
                    K[:, :, 0] = beta * np.maximum(wm, wn) * phi1(-beta * np.abs(Em - En))
                else:
                    K[:, :, iw - ws] = (wn - wm) / (1j * om[iw] + (Em - En))
            for (p, q, r, s) in keys:
                # A[m, n] B[n, m] with A = c^+_p c_q and B = c^+_s c_r
                AB = quad[(p, q)][b] * quad[(s, r)][b].T
                out[(p, q, r, s)][ws:we] += np.einsum('mn,mnw->w', AB, K)

    for (p, q, r, s) in keys:
        out[(p, q, r, s)][0] -= beta * expval(quad[(p, q)]) * expval(quad[(s, r)])
    return out


def _krylov_solve(solver, A, b, x0, rtol, maxiter):
    """scipy.sparse.linalg solver with a relative tolerance (keyword 'rtol' or, before SciPy 1.12, 'tol')"""
    import inspect
    kw = {'rtol': rtol} if 'rtol' in inspect.signature(solver).parameters else {'tol': rtol}
    return solver(A, b, x0=x0, atol=0.0, maxiter=maxiter, **kw)


def chiloc_ph_krylov(beta, sectors, pair_op, keys, num_wb, weight_threshold=1e-10,
                     rtol=1e-10, maxiter=None, max_elements=4000000, cut_weight=1e-6, progress=False):
    """
    Local susceptibility chi_loc (connected part, see chiloc_ph) from the computed low-lying
    eigenstates of each particle-number sector and linear equations for the rest.

    Let C be the computed eigenstates of a sector and Q = 1 - sum_{m in C} |m><m| the projector
    onto their complement. The states outside C are treated as thermally empty. Then

        chi = chi_CC
              + sum_{n in C} w_n [ <n| B Q (H - E_n + i Omega)^{-1} Q A |n>
                                  + <n| A Q (H - E_n - i Omega)^{-1} Q B |n> ],

    with A = c^+_p c_q and B = c^+_s c_r, where chi_CC is the Lehmann sum (chiloc_ph) over the
    pairs of computed states, including the disconnected part. The resolvents act on the
    complement of C only, whose energies are above the highest computed one (the eigenstates are
    the lowest ones of the sector), so Omega = 0 is regular. The vectors are projected with Q
    (twice) before and after each solve.

    Parameters
    ----------
    sectors : list of dict with
        'H' : sparse Hamiltonian of the sector (Fock basis)
        'E' : computed (lowest) eigen-energies, sorted
        'V' : eigenvectors, shape (dim, len(E))
    pair_op : function (b, i, j) -> sparse matrix of c^+_i c_j in sector b (Fock basis) or None
    keys : list of (p, q, r, s)
    weight_threshold : states with a smaller Boltzmann weight are not used as initial states
    rtol, maxiter : of the iterative solvers (conjugate gradient at Omega = 0, BiCGSTAB
                    otherwise, with GMRES as fallback)
    cut_weight : in a sector that is not computed completely, the computed states with a Boltzmann
                 weight below cut_weight are removed from C, i.e., treated like the states not computed
                 (the states near the cut, whose equations at Omega = 0 may be ill-conditioned by nearly
                 degenerate states not computed); an error is raised if the highest computed state of
                 such a sector has a larger weight (the states not computed may then be relevant).
                 None: all computed states are used and there is no check.
    progress : print the progress and the estimated remaining time

    Returns
    -------
    dict : key -> complex array of shape (num_wb,)
    """
    import scipy.sparse.linalg as spla

    om = 2 * np.pi * np.arange(num_wb) / beta

    # In a sector not computed completely, the computed states with a weight below cut_weight are
    # removed from C, i.e., treated like the states not computed (their pairs with the states kept
    # are then in the resolvent terms). The weights within C remain Boltzmann weights, as assumed by
    # the Lehmann sum (chiloc_ph) at Omega = 0.
    sectors = [dict(sec) for sec in sectors]
    if cut_weight is not None:
        eig_all = EigenSystem([np.asarray(sec['E'], dtype=float) for sec in sectors], beta)
        for b, sec in enumerate(sectors):
            E = np.asarray(sec['E'], dtype=float)
            if 0 < E.size < sec['H'].shape[0]:
                if eig_all.weights[b][-1] > cut_weight:
                    raise RuntimeError(
                        "chi_loc (Krylov): the highest computed eigenstate of a sector (dim {}, E = {}) has the "
                        "Boltzmann weight {:.2e} > {:.0e} (chiloc_weight_threshold); the states not computed "
                        "may be relevant. Increase n_eigen.".format(
                            sec['H'].shape[0], E[-1], eig_all.weights[b][-1], cut_weight))
                keep = eig_all.weights[b] > cut_weight
                sec['E'], sec['V'] = E[keep], np.asarray(sec['V'])[:, keep]
        if all(np.asarray(sec['E']).size == 0 for sec in sectors):
            raise RuntimeError("chi_loc (Krylov): no state has a Boltzmann weight above chiloc_weight_threshold "
                               "= {:.0e}; reduce it.".format(cut_weight))
    E_blocks = [np.asarray(sec['E'], dtype=float) for sec in sectors]
    eig = EigenSystem(E_blocks, beta)

    ops = set()
    for (p, q, r, s) in keys:
        ops.update([(p, q), (s, r), (q, p), (r, s)])
    ops = sorted(ops)

    # chi over the pairs of computed states
    quad = {}
    for (i, j) in ops:
        quad[(i, j)] = []
        for b, sec in enumerate(sectors):
            A = pair_op(b, i, j)
            V = sec['V']
            quad[(i, j)].append(np.zeros((V.shape[1],) * 2) if A is None else V.conj().T @ (A @ V))
    out = chiloc_ph(eig, quad, keys, num_wb, max_elements=max_elements)
    if num_wb == 0:
        return out

    n_solves = 0
    n_initial = sum(int(np.count_nonzero(eig.weights[b] > weight_threshold)) for b, sec in enumerate(sectors)
                    if sec['V'].shape[1] < sec['H'].shape[0])
    progress = _Progress("chi_loc (Krylov) initial states", n_initial, progress)
    for b, sec in enumerate(sectors):
        H, V = sec['H'], sec['V']
        dim = H.shape[0]
        if V.shape[1] >= dim:
            continue            # all states of the sector are computed: chi_CC is exact
        dtype = np.result_type(H.dtype, V.dtype, complex)
        Vh = V.conj().T

        def project(x):
            for _ in range(2):
                x = x - V @ (V.conj().T @ x)
            return x

        for n in np.flatnonzero(eig.weights[b] > weight_threshold):
            E_n, v_n = E_blocks[b][n], V[:, n]
            # Q c^+_i c_j |n>
            rhs = {}
            for (i, j) in ops:
                A = pair_op(b, i, j)
                rhs[(i, j)] = None if A is None else project(A @ v_n)

            def solve(r, shift, x0=None):
                """x = Q (H - E_n + shift)^{-1} Q r

                The operator Q (H - z) Q + P (z = E_n - shift) is applied with one projection per side
                (V is orthonormal): c = V^+ x, q = x - V c, y = (H - z) q, result = y - V (V^+ y - c).
                It does not assume that V are exact eigenvectors of H.
                """
                def matvec(x):
                    c_ = Vh @ x
                    q = x - V @ c_
                    y = H @ q - (E_n - shift) * q
                    return y - V @ (Vh @ y - c_)
                L = spla.LinearOperator((dim, dim), matvec=matvec, dtype=dtype)
                if shift == 0:
                    x, info = _krylov_solve(spla.cg, L, r, x0, rtol, maxiter)
                else:
                    x, info = _krylov_solve(spla.bicgstab, L, r, x0, rtol, maxiter)
                    if info != 0:
                        x, info = _krylov_solve(spla.gmres, L, r, x, rtol, maxiter)
                if info != 0:
                    hint = ("" if shift != 0 else
                            " At Omega = 0 this typically means that a state not computed is (nearly) "
                            "degenerate with the computed state E_n, e.g., the cut at n_eigen splits a "
                            "multiplet. Increase n_eigen so that the multiplets at the cut are complete.")
                    raise RuntimeError("chi_loc (Krylov): the iterative solver did not converge "
                                       "(info={}, E_n={}, shift={}).{}".format(info, E_n, shift, hint))
                return project(x)

            # X[(i, j)][iw, sign] = Q (H - E_n + sign i Omega)^{-1} Q c^+_i c_j |n>
            # For real H and vectors, the solution for -i Omega is the complex conjugate of that for
            # +i Omega. The solution for the previous frequency is the initial guess.
            X = {}
            for key_op, r in rhs.items():
                if r is None or not np.any(r):
                    X[key_op] = None
                    continue
                real = np.isrealobj(H) and np.isrealobj(r)
                X[key_op] = {}
                x_prev = {}
                for iw in range(num_wb):
                    for sign in ((+1,) if iw == 0 or real else (+1, -1)):
                        x0 = x_prev.get(sign, x_prev.get(+1))
                        X[key_op][iw, sign] = solve(r.astype(dtype), sign * 1j * om[iw], x0)
                        x_prev[sign] = X[key_op][iw, sign]
                        n_solves += 1
                    if iw > 0 and real:
                        X[key_op][iw, -1] = X[key_op][iw, +1].conj()
            w_n = eig.weights[b][n]
            for (p, q, r, s) in keys:
                val = out[(p, q, r, s)]
                xa, xb = X[(p, q)], X[(s, r)]
                ra, rb = rhs[(r, s)], rhs[(q, p)]     # Q B^+ |n>, Q A^+ |n>
                for iw in range(num_wb):
                    sm = +1 if iw == 0 else -1
                    if xa is not None and ra is not None:
                        val[iw] += w_n * np.vdot(ra, xa[iw, +1])
                    if xb is not None and rb is not None:
                        val[iw] += w_n * np.vdot(rb, xb[iw, sm])
            progress.update()
    print(" chi_loc (Krylov): {} linear solves".format(n_solves), flush=True)
    return out


def ph_keys(n_flavors, spin_conserve):
    """
    List of (i1, i2, i3, i4) for X_loc / chi_loc.
    If spin_conserve, keep only those that conserve S_z
    (flavor index = orb + n_orb * spin), as in pomerol2dcore.
    """
    n_orb = n_flavors // 2
    keys = []
    for i1 in range(n_flavors):
        for i2 in range(n_flavors):
            for i3 in range(n_flavors):
                for i4 in range(n_flavors):
                    if spin_conserve:
                        s1, s2, s3, s4 = (i // n_orb for i in (i1, i2, i3, i4))
                        if s1 + s4 != s2 + s3:
                            continue
                    keys.append((i1, i2, i3, i4))
    return keys
