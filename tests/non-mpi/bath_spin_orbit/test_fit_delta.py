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
    np.random.seed(0)   # the fitting starts from random numbers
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
    np.random.seed(0)
    eps_fit, hyb_fit = extract_bath_params(delta_iw, BETA, ['up', 'down'], 2)
    np.testing.assert_allclose(_delta(eps_fit, hyb_fit), delta, atol=1e-4)
