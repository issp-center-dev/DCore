"""
Self-energy on the real-frequency axis from the scipy/sparse exact-diagonalization solver
"""
import numpy as np
import pytest

from dcore._dispatcher import GfImFreq, MeshReFreq
from dcore.anacont import pade
from dcore.dmft_core import solve_impurity_model
from dcore.impurity_solvers.scipy_sparse import ScipySolver
from dcore.tools import make_block_gf

BETA = 5.0
MESH = (-3.0, 3.0, 61)
ETA = 0.1
Z = np.linspace(*MESH) + 1j * ETA


def _umat(U):
    u_mat = np.zeros((2, 2, 2, 2))
    u_mat[0, 1, 0, 1] = u_mat[1, 0, 1, 0] = U
    return u_mat


def _make_solver(U, eps, hyb, eps_bath, n_iw=1000):
    """Single-orbital Anderson model"""
    gf_struct = {'up': [0], 'down': [0]}
    sol = ScipySolver(BETA, gf_struct, _umat(U), n_iw)
    G0 = make_block_gf(GfImFreq, gf_struct, BETA, n_iw)
    iw = 1j * (2 * np.arange(-n_iw, n_iw) + 1) * np.pi / BETA
    delta = sum(v ** 2 / (iw - e) for v, e in zip(hyb, eps_bath))
    for block in ['up', 'down']:
        G0[block].data[:, 0, 0] = 1 / (iw - eps - delta)
    sol.set_G0_iw(G0)
    return sol


def _params(**kwargs):
    params = dict(calc_Sigma_w=True, omega_min=MESH[0], omega_max=MESH[1], n_omega=MESH[2], eta=ETA)
    params.update(kwargs)
    return params


def _dense_gf(h0, U, z):
    """<<c_0; c_0^+>>(z) of the Hamiltonian the solver used, in the full Fock space"""
    n = h0.shape[0]
    cdag, sign = np.array([[0, 0], [1, 0]]), np.diag([1, -1])
    ops = []
    for i in range(n):
        op = np.eye(1)
        for m in [np.eye(2)] * i + [cdag] + [sign] * (n - i - 1):
            op = np.kron(op, m)
        ops.append(op)
    H = sum(h0[i, j] * ops[i] @ ops[j].T for i, j in np.ndindex(n, n))
    H = H + U * ops[0] @ ops[0].T @ ops[1] @ ops[1].T
    e, v = np.linalg.eigh(H)
    w = np.exp(-BETA * (e - e[0]))
    w /= w.sum()
    c = v.conj().T @ ops[0].T @ v   # <m|c|n>
    num = abs(c) ** 2 * (w[:, None] + w[None, :])
    return np.array([(num / (x + e[:, None] - e[None, :])).sum() for x in z])


def test_atom(tmp_path, monkeypatch):
    # Sigma(z) = U n + U^2 n (1-n) / (z - eps - U (1-n)), where n is the occupation per spin
    monkeypatch.chdir(tmp_path)
    U = 2.0
    sol = _make_solver(U=U, eps=-0.7, hyb=[], eps_bath=[])
    sol.solve(None, "", _params(n_bath=0))
    eps = np.load("h0.in.npy")[0, 0].real   # the level the solver used, obtained by fitting the tail of G0
    np.testing.assert_allclose(eps, -0.7, atol=1e-5)
    weights = np.exp(-BETA * np.array([0, eps, eps, 2 * eps + U]))
    n = (weights[1] + weights[3]) / weights.sum()
    ref = U * n + U ** 2 * n * (1 - n) / (Z - eps - U * (1 - n))
    sigma_w = sol.get_Sigma_w()
    for block in ['up', 'down']:
        np.testing.assert_allclose(sigma_w[block].data[:, 0, 0], ref, atol=1e-10)


@pytest.mark.parametrize("dim_full_diag", [1000, 1])
def test_anderson_model(tmp_path, monkeypatch, dim_full_diag):
    monkeypatch.chdir(tmp_path)
    U = 2.0
    np.random.seed(0)   # the bath fitting starts from random numbers
    sol = _make_solver(U=U, eps=-0.8, hyb=[0.6, 0.4], eps_bath=[-0.7, 0.9])
    sol.solve(None, "", _params(n_bath=2, dim_full_diag=dim_full_diag, n_eigen=30, weight_threshold=1e-12,
                                check_n_eigen=False))
    h0 = np.load("h0.in.npy")
    order = [0, 2, 3]   # impurity and bath sites with spin up
    h_up = h0[np.ix_(order, order)]
    g0_inv = [1 / np.linalg.inv(z * np.eye(3) - h_up)[0, 0] for z in Z]
    ref = g0_inv - 1 / _dense_gf(h0, U, Z)
    sigma_w = sol.get_Sigma_w()['up'].data[:, 0, 0]
    np.testing.assert_allclose(sigma_w, ref, atol=1e-6)
    assert np.all(sigma_w.imag < 0)


def _dense_gf_matrix(h0, U, z):
    """<<c_i; c_j^+>>(z) for the impurity orbitals i, j = 0, 1 in the full Fock space"""
    n = h0.shape[0]
    cdag, sign = np.array([[0, 0], [1, 0]]), np.diag([1, -1])
    ops = []
    for i in range(n):
        op = np.eye(1)
        for m in [np.eye(2)] * i + [cdag] + [sign] * (n - i - 1):
            op = np.kron(op, m)
        ops.append(op)
    H = sum(h0[i, j] * ops[i] @ ops[j].T for i, j in np.ndindex(n, n))
    H = H + U * ops[0] @ ops[0].T @ ops[1] @ ops[1].T
    e, v = np.linalg.eigh(H)
    w = np.exp(-BETA * (e - e[0]))
    w /= w.sum()
    c = [v.conj().T @ ops[i].T @ v for i in range(2)]   # <m|c_i|n>
    pole = e[:, None] - e[None, :]
    num = [[c[i] * c[j].conj() * (w[:, None] + w[None, :]) for j in range(2)] for i in range(2)]
    return np.array([[[(num[i][j] / (x + pole)).sum() for j in range(2)] for i in range(2)] for x in z])


@pytest.mark.parametrize("n_bath", [0, 1, 2])
def test_spin_orbit(tmp_path, monkeypatch, n_bath):
    # single block 'ud' with a complex spin-off-diagonal level
    monkeypatch.chdir(tmp_path)
    np.random.seed(0)
    U, n_iw = 2.0, 1000
    level = np.array([[-0.8, 0.2 - 0.3j], [0.2 + 0.3j, -0.6]])
    iw = 1j * (2 * np.arange(-n_iw, n_iw) + 1) * np.pi / BETA
    # different hybridization of the two spins, mixed so that Delta_{ab} != Delta_{ba}
    rot = np.array([[0.8, 0.6j], [0.6j, 0.8]])
    delta = sum((np.diag([v ** 2, 0.5 * v ** 2]) / (iw[:, None, None] - e)
                 for v, e in [(0.6, -0.7), (0.4, 0.9)][:n_bath]), np.zeros((2 * n_iw, 2, 2)))
    delta = rot @ delta @ rot.conj().T
    gf_struct = {'ud': [0, 1]}
    sol = ScipySolver(BETA, gf_struct, _umat(U), n_iw)
    G0 = make_block_gf(GfImFreq, gf_struct, BETA, n_iw)
    G0['ud'].data[:] = np.linalg.inv(iw[:, None, None] * np.eye(2) - delta - level)
    sol.set_G0_iw(G0)
    sol.solve(None, "", _params(n_bath=n_bath, weight_threshold=1e-14))
    h0 = np.load("h0.in.npy")   # impurity orbitals first

    def sigma(z):
        g0 = np.array([np.linalg.inv(x * np.eye(h0.shape[0]) - h0)[:2, :2] for x in z])
        return np.linalg.inv(g0) - np.linalg.inv(_dense_gf_matrix(h0, U, z))

    assert abs(h0[0, 1]) > 0.1
    np.testing.assert_allclose(h0, h0.conj().T, atol=1e-14)
    np.testing.assert_allclose([np.linalg.inv(x * np.eye(len(h0)) - h0)[:2, :2] for x in iw[n_iw:]],
                               G0['ud'].data[n_iw:], atol=1e-4)
    np.testing.assert_allclose(sol.get_Sigma_w()['ud'].data, sigma(Z), atol=1e-8)
    np.testing.assert_allclose(sol.get_Sigma_iw()['ud'].data[n_iw:n_iw + 10], sigma(iw[n_iw:n_iw + 10]), atol=1e-8)


def test_spin_polarized(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    np.random.seed(0)
    U, n_iw = 2.0, 1000
    gf_struct = {'up': [0], 'down': [0]}
    iw = 1j * (2 * np.arange(-n_iw, n_iw) + 1) * np.pi / BETA
    G0 = make_block_gf(GfImFreq, gf_struct, BETA, n_iw)
    for block, level, v, e in [('up', -1.2, 0.6, -0.7), ('down', -0.4, 0.3, 0.9)]:
        G0[block].data[:, 0, 0] = 1 / (iw - level - v ** 2 / (iw - e))
    sol = ScipySolver(BETA, gf_struct, _umat(U), n_iw)
    sol.set_G0_iw(G0)
    sol.solve(None, "", _params(n_bath=1, weight_threshold=1e-14))
    h0 = np.load("h0.in.npy")
    g0 = np.array([np.diag(np.linalg.inv(z * np.eye(4) - h0))[:2] for z in Z])
    g = np.diagonal(_dense_gf_matrix(h0, U, Z), axis1=1, axis2=2)
    ref = 1 / g0 - 1 / g
    assert abs(ref[:, 0] - ref[:, 1]).max() > 0.1
    for i, block in enumerate(['up', 'down']):
        np.testing.assert_allclose(sol.get_Sigma_w()[block].data[:, 0, 0], ref[:, i], atol=1e-8)


@pytest.mark.parametrize("ncv_omega, converged", [(5, False), (500, True)])
def test_warning_for_lanczos_steps(tmp_path, monkeypatch, capsys, ncv_omega, converged):
    monkeypatch.chdir(tmp_path)
    np.random.seed(0)
    sol = _make_solver(U=2.0, eps=-0.8, hyb=[0.6, 0.4, 0.5], eps_bath=[-0.7, 0.9, 0.1])
    sol.solve(None, "", _params(n_bath=3, dim_full_diag=1, n_eigen=20, check_n_eigen=False, ncv_omega=ncv_omega))
    assert ("WARNING: The real-frequency Green's function is not converged. Increase ncv_omega{int}" in capsys.readouterr().out) != converged


def test_analytic_continuation(tmp_path, monkeypatch):
    # The self-energy of the atom has a single pole, which the Pade approximation reproduces.
    # With noise in Sigma(iw), it deviates from Sigma_w.
    monkeypatch.chdir(tmp_path)
    sol = _make_solver(U=2.0, eps=-0.7, hyb=[], eps_bath=[])
    sol.solve(None, "", _params(n_bath=0))
    sigma_w = sol.get_Sigma_w()['up'].data[:, 0, 0]
    sigma_iw = sol.get_Sigma_iw()['up'].data

    def error(data):
        params = dict(iomega_max=-1, n_min=0, n_max=10, eta=ETA)
        return abs(pade.anacont({'data0': data}, BETA, MeshReFreq(*MESH), params)['data0'][:, 0, 0] - sigma_w).max()

    max_sigma = abs(sigma_w).max()
    assert error(sigma_iw) < 1e-2 * max_sigma
    noise = 1e-2 * np.random.default_rng(0).normal(size=sigma_iw.shape)
    assert error(sigma_iw + noise + noise[::-1]) > 1e-1 * max_sigma


def test_default(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    sol = _make_solver(U=2.0, eps=-1.0, hyb=[], eps_bath=[])
    sol.solve(None, "", dict(n_bath=0))
    assert sol.get_Sigma_w() is None


def test_solve_impurity_model(tmp_path, monkeypatch):
    # through the DMFT driver, which passes the mesh to the solver
    monkeypatch.chdir(tmp_path)
    n_iw = 1000   # the error of the local level, obtained by fitting the tail of G0, decreases with n_iw
    gf_struct = {'up': [0], 'down': [0]}
    iw = 1j * (2 * np.arange(-n_iw, n_iw) + 1) * np.pi / BETA
    Sigma_iw = make_block_gf(GfImFreq, gf_struct, BETA, n_iw)
    Gloc_iw = make_block_gf(GfImFreq, gf_struct, BETA, n_iw)
    for block in ['up', 'down']:
        Sigma_iw[block].data[:, 0, 0] = 1 + 1 / iw
        Gloc_iw[block].data[:, 0, 0] = 1 / (iw - 1 / iw)
    r = solve_impurity_model('scipy/sparse', dict(n_bath=0, eta=ETA), "", 'None', _umat(2.0), gf_struct, BETA, n_iw,
                             Sigma_iw, Gloc_iw, MESH, 0, 'work')
    np.testing.assert_allclose(r['Sigma_w']['up'].data[:, 0, 0], 1 + 1 / Z, atol=1e-4)
