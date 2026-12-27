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
import scipy.sparse as sp
import pytest
# Load the standalone solver without importing the backend-dependent solver registry.
import importlib.util
from pathlib import Path
import sys
from unittest.mock import patch

_solver_dir = Path(__file__).resolve().parents[3] / 'src/dcore/impurity_solvers'


def _load_module(name, filename):
    spec = importlib.util.spec_from_file_location(name, _solver_dir / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_lanczos = _load_module('lanczos', 'lanczos.py')
with patch.dict(sys.modules, {'dcore.impurity_solvers.lanczos': _lanczos}):
    _solver = _load_module('scipy_sparse_main', 'scipy_sparse_main.py')
calc_gf_Lehmann = _solver.calc_gf_Lehmann
_dense_eigh = _solver._dense_eigh


def _reference_lehmann(iws, Cdag, spin_conserve, eigvec, E_n, evx, vvx, pm):
    nf = Cdag.size; niw = iws.size; dim = evx.size
    gf = np.zeros((nf, nf, niw), dtype=complex)
    cdag_im = np.empty((nf, dim), dtype=complex)
    for i in range(nf):
        cdag_im[i] = vvx.conj().T @ Cdag[i] @ eigvec
    for l, iw in enumerate(iws):
        den = 1/(iw - evx + E_n) if pm == +1 else 1/(iw + evx - E_n)
        for i, j in np.ndindex(nf, nf):
            if spin_conserve and (i // (nf//2) != j // (nf//2)):
                continue
            gf[i, j, l] = np.einsum("m,m,m", cdag_im[i].conj(), den, cdag_im[j])
    return gf


def _rand_case(seed, nf=4, dim=6, niw=5):
    rng = np.random.default_rng(seed)
    def cx(shape):
        return rng.standard_normal(shape) + 1j*rng.standard_normal(shape)
    Cdag = np.empty(nf, dtype=object)
    for i in range(nf):
        Cdag[i] = sp.csr_matrix(cx((dim, dim)))
    eigvec = cx(dim)
    evx = rng.standard_normal(dim)
    vvx = cx((dim, dim))
    iws = 1j * (2*np.arange(niw)+1) * np.pi / 10.0
    return iws, Cdag, eigvec, evx, vvx


@pytest.mark.parametrize("pm", [+1, -1])
@pytest.mark.parametrize("spin_conserve", [True, False])
def test_lehmann_matches_reference(pm, spin_conserve):
    iws, Cdag, eigvec, evx, vvx = _rand_case(
        seed=(0 if pm == +1 else 1) + (10 if spin_conserve else 0)
    )
    ref = _reference_lehmann(iws, Cdag, spin_conserve, eigvec, 0.3, evx, vvx, pm)
    got = calc_gf_Lehmann(iws, Cdag, spin_conserve, eigvec, 0.3, evx, vvx, pm)
    assert got.shape == ref.shape
    assert np.allclose(got, ref, atol=1e-12)


@pytest.mark.parametrize("driver", ["evr", "evd", "ev", "evx"])
def test_dense_eigh_cpu_matches_scipy(driver):
    import scipy.linalg, scipy.sparse as sp
    rng = np.random.default_rng(0)
    A = rng.standard_normal((8, 8)) + 1j*rng.standard_normal((8, 8))
    H = sp.csr_matrix(A + A.conj().T)          # Hermitian
    w, v = _dense_eigh(H, np, driver=driver)
    w_ref = scipy.linalg.eigh(H.toarray(), eigvals_only=True)
    assert np.allclose(np.sort(w), np.sort(w_ref), atol=1e-10)
    # eigenpairs reconstruct H
    assert np.allclose((v * w) @ v.conj().T, H.toarray(), atol=1e-9)


@pytest.mark.parametrize("driver", ["evr", "evd"])
def test_dense_eigh_degenerate_spectrum(driver):
    # Highly degenerate spectrum, as in particle-hole symmetric ED blocks
    import scipy.sparse as sp
    rng = np.random.default_rng(3)
    Q, _ = np.linalg.qr(rng.standard_normal((40, 40)))
    w_ref = np.repeat([-1.0, 0.0, 2.0, 5.0], 10)
    H = sp.csr_matrix((Q * w_ref) @ Q.T)
    w, v = _dense_eigh(H, np, driver=driver)
    np.testing.assert_allclose(w, w_ref, atol=1e-10)
    np.testing.assert_allclose(v.T @ v, np.eye(40), atol=1e-10)
    np.testing.assert_allclose((v * w) @ v.T, H.toarray(), atol=1e-10)


def test_invalid_eigh_driver_rejected(tmp_path, monkeypatch):
    import json
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', ['scipy_sparse_main.py', 'input.json'])
    Path('input.json').write_text(json.dumps(dict(
        n_flavors=2, n_sites=1, beta=5.0, n_eigen=4, n_iw=13, flag_spin_conserve=1,
        dim_full_diag=10, particle_numbers='all', weight_threshold=0.0, ncv=None,
        eigen_solver='eigsh', gf_solver='bicgstab', check_n_eigen=True,
        check_orthonormality=True, file_h0='h0.npy', file_umat='umat.npy',
        eigh_driver='gvd')))
    with pytest.raises(ValueError, match="eigh_driver"):
        _solver.main()


def test_dense_eigh_default_driver_without_driver_argument(monkeypatch):
    # SciPy < 1.5: scipy.linalg.eigh has no driver argument
    import scipy.linalg, scipy.sparse as sp
    orig = scipy.linalg.eigh
    monkeypatch.setattr(scipy.linalg, 'eigh', lambda a: orig(a))
    H = sp.csr_matrix(np.diag([3.0, 1.0, 2.0]))
    w, _ = _dense_eigh(H, np)
    np.testing.assert_allclose(w, [1.0, 2.0, 3.0])


def test_eigh_driver_rejected_without_driver_argument(tmp_path, monkeypatch):
    import json, scipy.linalg
    orig = scipy.linalg.eigh
    monkeypatch.setattr(scipy.linalg, 'eigh', lambda a: orig(a))
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', ['scipy_sparse_main.py', 'input.json'])
    Path('input.json').write_text(json.dumps(dict(
        n_flavors=2, n_sites=1, beta=5.0, n_eigen=4, n_iw=13, flag_spin_conserve=1,
        dim_full_diag=10, particle_numbers='all', weight_threshold=0.0, ncv=None,
        eigen_solver='eigsh', gf_solver='bicgstab', check_n_eigen=True,
        check_orthonormality=True, file_h0='h0.npy', file_umat='umat.npy',
        eigh_driver='evd')))
    with pytest.raises(ValueError, match="SciPy >= 1.5"):
        _solver.main()


class _FakeCupy:
    # minimal shim: behaves like numpy but is a distinct module identity,
    # and provides asnumpy, so the xp-is-not-np branches execute.
    def __getattr__(self, k):
        import numpy as _np
        return getattr(_np, k)
    @staticmethod
    def asnumpy(a):
        import numpy as _np
        return _np.asarray(a)


def test_lehmann_xp_branch_executes():
    iws, Cdag, eigvec, evx, vvx = _rand_case(seed=7)
    ref = _reference_lehmann(iws, Cdag, False, eigvec, 0.1, evx, vvx, +1)
    got = calc_gf_Lehmann(iws, Cdag, False, eigvec, 0.1, evx, vvx, +1, xp=_FakeCupy())
    assert np.allclose(got, ref, atol=1e-12)


def test_gpu_matches_cpu_if_available():
    cupy = pytest.importorskip("cupy")
    try:
        if cupy.cuda.runtime.getDeviceCount() < 1:
            pytest.skip("no CUDA device")
    except Exception:
        pytest.skip("no usable CUDA device")
    import scipy.sparse as sp
    rng = np.random.default_rng(1)
    A = rng.standard_normal((32, 32)) + 1j*rng.standard_normal((32, 32))
    H = sp.csr_matrix(A + A.conj().T)
    w_cpu, _ = _dense_eigh(H, np)
    w_gpu, _ = _dense_eigh(H, cupy)
    assert np.allclose(np.sort(w_cpu), np.sort(w_gpu), rtol=1e-10, atol=1e-10)
    iws, Cdag, eigvec, evx, vvx = _rand_case(seed=2)
    g_cpu = calc_gf_Lehmann(iws, Cdag, False, eigvec, 0.2, evx, vvx, +1, xp=np)
    g_gpu = calc_gf_Lehmann(iws, Cdag, False, eigvec, 0.2, evx, vvx, +1, xp=cupy)
    assert np.allclose(g_cpu, g_gpu, rtol=1e-10, atol=1e-12)


@pytest.mark.parametrize("pm", [+1, -1])
@pytest.mark.parametrize("spin_conserve", [True, False])
@pytest.mark.parametrize("device", [False, True])
def test_lehmann_bounds_frequency_workspace(monkeypatch, pm, spin_conserve, device):
    iws, Cdag, eigvec, evx, vvx = _rand_case(seed=19, niw=13)
    monkeypatch.setattr(_solver, '_LEHMANN_CHUNK_BYTES', 5 * evx.size * 16, raising=False)
    shapes = []
    original = np.einsum

    def einsum(expression, ci, ene, cj):
        shapes.append(ene.shape)
        return original(expression, ci, ene, cj)

    ref = _reference_lehmann(iws, Cdag, spin_conserve, eigvec, 0.3, evx, vvx, pm)
    monkeypatch.setattr(np, 'einsum', einsum)
    got = calc_gf_Lehmann(iws, Cdag, spin_conserve, eigvec, 0.3, evx, vvx, pm,
                         xp=_FakeCupy() if device else np)
    np.testing.assert_allclose(got, ref, atol=1e-12)
    assert shapes == [(5, 6), (5, 6), (3, 6)]


@pytest.mark.parametrize('device', [False, True])
def test_atomic_green_function(tmp_path, monkeypatch, device):
    import json
    from dcore import gpu
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', ['scipy_sparse_main.py', 'input.json'])
    requested = []

    def backend(use_gpu):
        requested.append(use_gpu)
        return (_FakeCupy(), True) if use_gpu else (np, False)

    monkeypatch.setattr(gpu, 'get_backend', backend)
    np.save('h0.npy', -np.eye(2))
    umat = np.zeros((2, 2, 2, 2))
    umat[0, 1, 0, 1] = umat[1, 0, 1, 0] = 2.0
    np.save('umat.npy', umat)
    params = dict(n_flavors=2, n_sites=1, beta=5.0, n_eigen=4, n_iw=13,
                  flag_spin_conserve=1, dim_full_diag=10, particle_numbers='all',
                  weight_threshold=0.0, ncv=None, eigen_solver='eigsh',
                  gf_solver='bicgstab', check_n_eigen=True, check_orthonormality=True,
                  file_h0='h0.npy', file_umat='umat.npy', gpu=device)
    Path('input.json').write_text(json.dumps(params))
    _solver.main()
    iw = 1j * (2 * np.arange(13) + 1) * np.pi / params['beta']
    expected = 0.5 / (iw - 1) + 0.5 / (iw + 1)
    gf = np.load('gf.npy')
    np.testing.assert_allclose(gf[0, 0], expected, atol=1e-12)
    np.testing.assert_allclose(gf[1, 1], expected, atol=1e-12)
    np.testing.assert_allclose(gf[0, 1], 0, atol=1e-12)
    np.testing.assert_allclose(gf[1, 0], 0, atol=1e-12)
    assert requested == [device]


def _hermitian_case(seed, nf, dim=12):
    # Random excited sector: a Hermitian H and its eigenpairs for the Lehmann formula
    iws, Cdag, eigvec, _, _ = _rand_case(seed, nf=nf, dim=dim)
    rng = np.random.default_rng(100 + seed)
    A = rng.standard_normal((dim, dim)) + 1j*rng.standard_normal((dim, dim))
    H = sp.csr_matrix(A + A.conj().T)
    evx, vvx = np.linalg.eigh(H.toarray())
    return iws, Cdag, eigvec, H, evx, vvx


@pytest.mark.parametrize("pm", [+1, -1])
@pytest.mark.parametrize("nf", [2, 4, 6])  # 1, 2 and 3 orbitals
def test_iterative_matches_lehmann(nf, pm):
    iws, Cdag, eigvec, H, evx, vvx = _hermitian_case(seed=nf, nf=nf)
    ref = calc_gf_Lehmann(iws, Cdag, True, eigvec, 0.3, evx, vvx, pm)
    got = _solver.calc_gf_iterative(iws, Cdag, True, eigvec, 0.3, H, pm, 'spsolve')
    np.testing.assert_allclose(got, ref, atol=1e-10)


@pytest.mark.parametrize("pm", [+1, -1])
@pytest.mark.parametrize("nf", [2, 4, 6])  # 1, 2 and 3 orbitals
def test_lanczos_matches_lehmann(nf, pm):
    iws, Cdag, eigvec, H, evx, vvx = _hermitian_case(seed=nf, nf=nf)
    ref = calc_gf_Lehmann(iws, Cdag, True, eigvec, 0.3, evx, vvx, pm)
    got = _solver.calc_gf_lanczos(iws, Cdag, True, eigvec, 0.3, H, pm, ncv=H.shape[0])
    np.testing.assert_allclose(got, ref, atol=1e-10)


def _lanczos_gf(H, v, omega, ncv, **kwargs):
    return _lanczos.LanczosEigenSolver(H).calc_gf(omega, v, ncv, **kwargs)


def test_lanczos_gf_keeps_input_vector():
    _, _, v, H, _, _ = _hermitian_case(seed=1, nf=4)
    v = 3.0 * v
    v_org = v.copy()
    _lanczos_gf(H, v, np.array([1j]), ncv=4)
    np.testing.assert_array_equal(v, v_org)


def test_lanczos_gf_stops_when_krylov_space_is_exhausted():
    # H does not mix the first two states with the others: the Krylov space has dimension 2
    H = sp.block_diag([[[1.0, 0.5], [0.5, -1.0]], np.diag(np.arange(2.0, 8.0))]).tocsr()
    v = np.zeros(8, dtype=complex)
    v[0] = 2.0
    omega = np.linspace(-3, 3, 7) + 0.1j
    ref = [4 * np.linalg.inv(w * np.eye(8) - H.toarray())[0, 0] for w in omega]
    np.testing.assert_allclose(_lanczos_gf(H, v, omega, ncv=8), ref, atol=1e-10)


def test_lanczos_gf_of_zero_vector_is_zero():
    # e.g. c|n> of an orbital that is empty in |n>
    _, _, v, H, _, _ = _hermitian_case(seed=3, nf=4)
    got = _lanczos_gf(H, 0 * v, np.array([0.1j, 1.0 + 0.1j]), ncv=4)
    np.testing.assert_array_equal(got, 0)


def test_lanczos_gf_without_reorthogonalization_on_real_axis():
    dim = 400
    rng = np.random.default_rng(4)
    ev = np.sort(rng.uniform(-3, 3, dim))
    H = sp.diags(ev).tocsr()
    v = rng.standard_normal(dim) + 0j
    omega = np.linspace(-4, 4, 41) + 0.1j
    ref = (np.abs(v)**2 / (omega[:, None] - ev)).sum(axis=1)
    got = _lanczos_gf(H, v, omega, ncv=300, reorthogonalize=False)
    np.testing.assert_allclose(got, ref, atol=1e-6 * np.abs(ref).max())


def _run_main(tmp_path, monkeypatch, h0, umat, **kwargs):
    import json
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, 'argv', ['scipy_sparse_main.py', 'input.json'])
    np.save('h0.npy', h0)
    np.save('umat.npy', umat)
    params = dict(n_flavors=umat.shape[0], n_sites=h0.shape[0] // 2, beta=5.0, n_eigen=4, n_iw=13,
                  flag_spin_conserve=1, dim_full_diag=10, particle_numbers='all',
                  weight_threshold=0.0, ncv=None, eigen_solver='eigsh',
                  gf_solver='bicgstab', check_n_eigen=False, check_orthonormality=True,
                  file_h0='h0.npy', file_umat='umat.npy')
    params.update(kwargs)
    Path('input.json').write_text(json.dumps(params))
    _solver.main()


def _hubbard_umat(U):
    umat = np.zeros((2, 2, 2, 2))
    umat[0, 1, 0, 1] = umat[1, 0, 1, 0] = U
    return umat


def test_real_frequency_gf_of_atom(tmp_path, monkeypatch):
    _run_main(tmp_path, monkeypatch, -np.eye(2), _hubbard_umat(2.0),
              omega_min=-2.0, omega_max=3.0, n_omega=11, eta=0.1)
    z = np.linspace(-2.0, 3.0, 11) + 0.1j
    expected = 0.5 / (z - 1) + 0.5 / (z + 1)
    gf_w = np.load('gf_w.npy')
    assert gf_w.shape == (2, 2, 11)
    np.testing.assert_allclose(gf_w[0, 0], expected, atol=1e-12)
    np.testing.assert_allclose(gf_w[1, 1], expected, atol=1e-12)
    np.testing.assert_allclose(gf_w[0, 1], 0, atol=1e-12)


def test_real_frequency_gf_is_not_calculated_by_default(tmp_path, monkeypatch):
    _run_main(tmp_path, monkeypatch, -np.eye(2), _hubbard_umat(2.0))
    assert not Path('gf_w.npy').exists()


@pytest.mark.parametrize("gf_solver", ['bicgstab', 'lanczos'])
def test_real_frequency_gf_without_full_diagonalization(tmp_path, monkeypatch, gf_solver):
    # Two impurity orbitals and two bath sites with complex hybridization, w1+ w2+ w1- w2- b1+ b2+ b1- b2-
    h1 = np.diag([-1.2, -0.8, 0.3, -0.4]).astype(complex)
    h1[0, 1], h1[0, 2], h1[0, 3], h1[1, 2], h1[1, 3] = 0.2 + 0.1j, 0.5, 0.3j, 0.4j, -0.3
    h1 = np.triu(h1) + np.triu(h1, 1).conj().T
    imp, bath = [0, 1], [2, 3]
    h0 = np.zeros((8, 8), dtype=complex)
    for s in range(2):
        order = [2*s, 2*s + 1, 4 + 2*s, 5 + 2*s]
        h0[np.ix_(order, order)] = h1[np.ix_(imp + bath, imp + bath)]
    umat = np.zeros((4, 4, 4, 4))
    for i, j in np.ndindex(4, 4):
        if i != j:
            umat[i, j, i, j] = 2.0 if i % 2 == j % 2 else 1.0
    kwargs = dict(beta=20.0, weight_threshold=1e-8, omega_min=-3.0, omega_max=3.0, n_omega=61, eta=0.05)

    _run_main(tmp_path, monkeypatch, h0, umat, dim_full_diag=100, **kwargs)
    ref = np.load('gf_w.npy')
    assert np.abs(ref[0, 1]).max() > 0.1

    _run_main(tmp_path, monkeypatch, h0, umat, dim_full_diag=1, n_eigen=12, gf_solver=gf_solver, ncv=70, **kwargs)
    np.testing.assert_allclose(np.load('gf_w.npy'), ref, atol=1e-6)


@pytest.mark.parametrize("reorthogonalize", [True, False])
@pytest.mark.parametrize("n, k", [(1, 1), (2, 1), (30, 1), (30, 2)])
def test_lanczos_gf_small_krylov_space(n, k, reorthogonalize):
    # v consists of k eigenvectors, so that the Lanczos iteration ends after k steps
    rng = np.random.default_rng(0)
    evec = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]
    eigval = np.linspace(-1, 2, n) + 0.5
    A = evec @ np.diag(eigval) @ evec.conj().T
    coef = np.array([0.7, 0.4])[:k]
    omega = np.array([0.5j, 1 + 0.1j, -3.0])
    ref = sum(c ** 2 / (omega - e) for c, e in zip(coef, eigval))
    gf = _lanczos.LanczosEigenSolver(A).calc_gf(omega, evec[:, :k] @ coef, ncv=n, reorthogonalize=reorthogonalize)
    np.testing.assert_allclose(gf, ref, atol=1e-10)


@pytest.mark.parametrize("ev, ncv, eta, converged", [
    (np.array([-1.0, 1.0]), 1, 0.1, False),   # one step is not enough
    (np.append(np.linspace(-1, 1, 200), [50.0, 90.0]), 1000, 0.003, False),   # orthogonality is lost
    (np.linspace(-3, 3, 400), 60, 0.05, False),
    (np.linspace(-3, 3, 400), 300, 0.1, True),
    (np.linspace(-3, 3, 5), 100, 0.01, True),   # the Krylov space is exhausted
])
def test_lanczos_gf_error(ev, ncv, eta, converged):
    v = np.random.default_rng(4).standard_normal(ev.size) + 0j
    omega = np.linspace(-4, 4, 41) + 1j * eta
    ref = (np.abs(v)**2 / (omega[:, None] - ev)).sum(axis=1)
    gf, error = _lanczos_gf(sp.diags(ev).tocsr(), v, omega, ncv, reorthogonalize=False, return_error=True)
    scale = abs(ref).max()
    actual = abs(gf - ref).max()
    assert (actual < 1e-6 * scale) == converged
    assert actual <= error + 1e-9 * scale   # not underestimated
    if converged:
        assert error < 1e-4 * scale


def test_lanczos_gf_error_needs_imaginary_part():
    with pytest.raises(ValueError):
        _lanczos_gf(sp.eye(2, format='csr'), np.array([1, 0j]), np.array([1.0 + 0j]), 2, return_error=True)


def test_lanczos_gf_error_of_zero_vector():
    _, error = _lanczos_gf(sp.eye(2, format='csr'), np.zeros(2, dtype=complex), np.array([1j]), 2, return_error=True)
    assert error == 0


def test_error_of_offdiagonal_elements(monkeypatch):
    # The errors of the four quadratic forms are added up in the off-diagonal elements in the worst case
    e = 0.01
    deviations = iter([-(1 + 1j) / np.sqrt(2) * e] * 2 + [e, 1j * e])

    def calc_gf(self, omega, v, ncv, reorthogonalize=True, return_error=False):
        return np.full(omega.size, next(deviations), dtype=complex), e

    monkeypatch.setattr(_solver.LanczosEigenSolver, 'calc_gf', calc_gf)
    Cdag = np.empty(2, dtype=object)
    Cdag[:] = [sp.csr_matrix((3, 3), dtype=complex)] * 2
    gf, error = _solver.calc_gf_lanczos(np.array([1j]), Cdag, False, np.zeros(3), 0.0, sp.eye(3, format='csr'), 1, 2,
                                        return_error=True)
    actual = np.abs(gf).max()  # the exact result is zero
    np.testing.assert_allclose(actual, (1 + np.sqrt(2)) * e)
    np.testing.assert_allclose(error, actual)
