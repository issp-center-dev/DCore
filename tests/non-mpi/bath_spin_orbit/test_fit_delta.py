"""
Fitting of the hybridization function by bath levels
"""
import numpy as np
import pytest

from dcore._dispatcher import GfImFreq
from dcore.tools import extract_bath_params, make_block_gf

BETA = 5.0
N_IW = 200
IW = 1j * (2 * np.arange(-N_IW, N_IW) + 1) * np.pi / BETA


def _delta(eps, hyb):
    return np.einsum('al,bl,wl->wab', hyb, np.conj(hyb), 1 / (IW[:, None] - eps))


def _fit(delta, n_bath, **kwargs):
    n = delta.shape[1]
    delta_iw = make_block_gf(GfImFreq, {'ud': list(range(n))}, BETA, N_IW)
    delta_iw['ud'].data[...] = delta
    return extract_bath_params(delta_iw, BETA, ['ud'], n_bath, **kwargs)


@pytest.mark.parametrize("n_orb", [2, 3])
def test_complex_hybridization(n_orb):
    """Off-diagonal elements with Delta_{ab} != Delta_{ba}, e.g. those between the spins with spin-orbit"""
    eps = np.array([-0.7, 0.9])
    hyb = np.array([[0.6, 0.3], [0.2 - 0.3j, 0.4j], [0.1j, 0.5 - 0.2j]])[:n_orb]
    delta = _delta(eps, hyb)
    assert abs(delta - delta.transpose(0, 2, 1)).max() > 0.1
    eps_fit, hyb_fit = _fit(delta, 2)
    np.testing.assert_allclose(_delta(eps_fit, hyb_fit), delta, atol=1e-4)


def test_weak_asymmetry():
    delta = _delta(np.array([-0.7, 0.9]), np.array([[0.6, 0.3], [0.2 + 0.002j, 0.4]]))
    eps_fit, hyb_fit = _fit(delta, 2, fit_gtol=1e-8)
    fit = _delta(eps_fit, hyb_fit)
    np.testing.assert_allclose(fit - fit.transpose(0, 2, 1), delta - delta.transpose(0, 2, 1), atol=1e-6)


def test_complex_hybridization_ph_symmetric():
    eps = np.array([-0.7, 0.7])
    delta = _delta(eps, np.array([[0.6, 0.3], [0.2 - 0.3j, 0.4j]]))
    eps_fit, hyb_fit = _fit(delta, 2, ph_symmetric=True)
    assert eps_fit[0] == -eps_fit[1]
    np.testing.assert_allclose(_delta(eps_fit, hyb_fit), delta, atol=1e-4)


@pytest.mark.parametrize("noise", [0, 1e-10])
def test_real_hybridization(noise):
    """The hybridization parameters stay real when real ones are sufficient."""
    delta = _delta(np.array([-0.7, 0.9]), np.array([[0.6, 0.3], [-0.2, 0.4]]))
    delta[:, 0, 1] += noise * 1j
    eps_fit, hyb_fit = _fit(delta, 2)
    assert hyb_fit.dtype == float
    np.testing.assert_allclose(_delta(eps_fit, hyb_fit), delta, atol=1e-4)


@pytest.mark.parametrize("hyb01", [(0.2, 0.2j), (0.2j, 0.2), (0.2j, -0.2j)])
def test_two_blocks(hyb01):
    """Real and complex hybridization parameters in the two spin blocks"""
    eps = np.array([-0.7, 0.9])
    delta_iw = make_block_gf(GfImFreq, {'up': [0, 1], 'down': [0, 1]}, BETA, N_IW)
    delta = np.zeros((2 * N_IW, 4, 4), dtype=complex)
    for i, (block, v) in enumerate(zip(['up', 'down'], hyb01)):
        s = slice(2 * i, 2 * i + 2)
        delta[:, s, s] = _delta(eps, np.array([[0.6, v], [0.3, 0.5]]))
        delta_iw[block].data[...] = delta[:, s, s]
    eps_fit, hyb_fit = extract_bath_params(delta_iw, BETA, ['up', 'down'], 2)
    np.testing.assert_allclose(_delta(eps_fit, hyb_fit), delta, atol=1e-4)


def _delta_semicircle():
    """Hybridization function which two bath levels cannot reproduce exactly"""
    e = np.linspace(-2, 2, 401)
    weight = np.sqrt(4 - e**2)
    weight /= weight.sum()
    g = np.einsum('l,wl->w', weight, 1 / (IW[:, None] - e))
    return np.einsum('w,ab->wab', g, np.array([[1.0, 0.3], [0.3, 0.5]])) + _delta(np.array([1.5]), np.array([[0.2], [0.9]]))


def test_fit_is_reproducible():
    """The result depends on neither the state of numpy.random nor the number of preceding fits"""
    delta = _delta_semicircle()
    state = np.random.get_state()
    try:
        np.random.seed(1234)
        eps, hyb = _fit(delta, 2)
        r = np.random.rand()   # not affected by the fitting
        np.random.seed(1234)
        assert np.random.rand() == r
        eps2, hyb2 = _fit(delta, 2)
    finally:
        np.random.set_state(state)
    np.testing.assert_array_equal(eps, eps2)
    np.testing.assert_array_equal(hyb, hyb2)


def test_fit_seed_and_n_fit(monkeypatch):
    """fit_seed changes the initial values, and n_fit is the number of them"""
    from scipy import optimize
    starts = []
    fmin_bfgs = optimize.fmin_bfgs

    def record(func, x0, **kwargs):
        starts.append(x0.copy())
        return fmin_bfgs(func, x0, **kwargs)

    monkeypatch.setattr(optimize, 'fmin_bfgs', record)
    delta = _delta_semicircle()

    def initial_values(**kwargs):
        starts.clear()
        _fit(delta, 2, **kwargs)
        return np.array(starts)

    default = initial_values()
    assert len(default) == 5
    np.testing.assert_array_equal(initial_values(fit_seed=0), default)
    assert not np.isclose(initial_values(fit_seed=1), default).any()
    more = initial_values(n_fit=8)
    assert len(more) == 8
    np.testing.assert_array_equal(more[:5], default)
    with pytest.raises(ValueError, match="n_fit"):
        _fit(delta, 2, n_fit=0)


@pytest.mark.parametrize("best", [0, 1, 2])
def test_best_fit_is_taken(monkeypatch, best):
    """The fittings end in different local minima, and the one closest to Delta(iw) is returned"""
    from scipy import optimize
    eps, hyb = np.array([-0.7, 0.9]), np.array([[0.6, 0.3], [-0.2, 0.4]])
    shifts = [0.3, 0.1, 0.2]
    shifts[best] = 0.01
    results = iter([np.append(eps + shift, hyb.ravel()) for shift in shifts])
    monkeypatch.setattr(optimize, 'fmin_bfgs', lambda *args, **kwargs: next(results))
    eps_fit, hyb_fit = _fit(_delta(eps, hyb), 2, n_fit=3)
    np.testing.assert_allclose(eps_fit, eps + 0.01)
    np.testing.assert_allclose(hyb_fit, hyb)
