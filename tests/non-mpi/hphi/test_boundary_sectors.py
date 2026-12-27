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
"""Green's function from the empty and the fully occupied states, which HPhi cannot run in the
Ne-only route. It is compared with the direct calculation in the Fock space. No HPhi needed.
"""

import numpy
import pytest

from dcore.impurity_solvers.hphi import boundary_sector_contributions


def _annihilation_operators(n):
    """Matrices of c_0 ... c_{n-1} in the Fock space (Jordan-Wigner)"""
    ops = []
    for i in range(n):
        m = numpy.eye(1)
        for j in range(n):
            m = numpy.kron(m, [[0, 1], [0, 0]] if i == j else numpy.diag([1, -1 if j < i else 1]))
        ops.append(m)
    return ops


def _random_hamiltonian(n_site, seed):
    """Random complex Hermitian terms in the format of trans.def and interall.def, with no spin
    conservation"""
    rng = numpy.random.default_rng(seed)
    flavors = [(i, s) for i in range(n_site) for s in range(2)]
    transfer = {}
    for a in flavors:
        for b in flavors:
            t = complex(rng.normal(), rng.normal())
            transfer[a + b] = transfer.get(a + b, 0) + t
            transfer[b + a] = transfer.get(b + a, 0) + t.conjugate()
    interall = []
    for _ in range(60):
        a, b, c, d = [flavors[k] for k in rng.integers(len(flavors), size=4)]
        u = complex(rng.normal(), rng.normal())
        interall.append(a + b + c + d + (u,))
        interall.append(d + c + b + a + (u.conjugate(),))
    return transfer, interall


@pytest.mark.parametrize("n_site, n_orb", [(1, 1), (2, 2), (2, 1), (3, 2)])
def test_boundary_sectors_match_fock_space(n_site, n_orb):
    transfer, interall = _random_hamiltonian(n_site, seed=n_site)
    iw = 1j * numpy.pi * 0.3 * (2 * numpy.arange(5) + 1)

    n = 2 * n_site
    c = _annihilation_operators(n)
    idx = lambda i, s: i + s * n_site
    ham = numpy.zeros((2**n, 2**n), dtype=complex)
    for (i1, s1, i2, s2), t in transfer.items():
        ham -= t * c[idx(i1, s1)].T @ c[idx(i2, s2)]
    for i1, s1, i2, s2, i3, s3, i4, s4, u in interall:
        ham += u * c[idx(i1, s1)].T @ c[idx(i2, s2)] @ c[idx(i3, s3)].T @ c[idx(i4, s4)]
    assert numpy.allclose(ham, ham.conj().T)

    results = boundary_sector_contributions(transfer, interall, n_site, n_orb, iw)
    assert [r[0] for r in results] == [0, n]
    for (_, g, energy), state in zip(results, [0, -1]):
        assert g.shape == (n_orb, 2, n_orb, 2, 1, len(iw))
        v = numpy.zeros(2**n)
        v[state] = 1
        e = (v @ ham @ v).real
        assert abs(energy - e) < 1e-10
        for l, z in enumerate(iw):
            add = numpy.linalg.inv((z + e) * numpy.eye(2**n) - ham)
            rem = numpy.linalg.inv((z - e) * numpy.eye(2**n) + ham)
            for o1, s1, o2, s2 in numpy.ndindex(n_orb, 2, n_orb, 2):
                c1, c2 = c[idx(o1, s1)], c[idx(o2, s2)]
                ref = v @ c1 @ add @ c2.T @ v + v @ c2.T @ rem @ c1 @ v
                assert abs(g[o1, s1, o2, s2, 0, l] - ref) < 1e-10
