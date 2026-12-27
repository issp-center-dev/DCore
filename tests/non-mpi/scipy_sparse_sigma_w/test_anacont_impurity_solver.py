"""
Real-frequency self-energy obtained from the impurity solver in dcore_anacont
"""
import os
import shutil

import numpy as np
import pytest

from dcore.dcore import dcore
from dcore.dcore_anacont import dcore_anacont
from dcore.dcore_pre import dcore_pre
from dcore.dcore_spectrum import dcore_spectrum
from dcore.dmft_core import _load_symm_generators
from dcore.impurity_solvers.scipy_sparse import ScipySolver

T = 0.5
INI = """
[model]
seedname = square_2orb
lattice = wannier90
ncor = 1
norb = 2
nelec = 1.8
kanamori = [(4.0, 2.4, 0.8)]
nk0 = 4
nk1 = 4
nk2 = 1

[system]
T = {T}
n_iw = 200
mu = 1.0
fix_mu = True

[impurity_solver]
name = {solver}
{solver_params}

[control]
max_step = 1
{control}

[post.anacont]
solver = impurity_solver
omega_min = -6.0
omega_max = 6.0
Nomega = 21

[post.anacont.impurity_solver]
eta = {eta}

[post.spectrum]
knode = [(G,0,0,0),(X,0.5,0,0)]
nk_line = 4
"""


def _prepare(tmp_path, monkeypatch, solver="scipy/sparse", solver_params="n_bath{int} = 0", eta=np.pi * T, control=""):
    shutil.copy(os.path.join(os.path.dirname(__file__), "../w90_two_orb/square_2orb_hr.dat"), tmp_path)
    monkeypatch.chdir(tmp_path)
    with open("dmft.ini", "w") as f:
        f.write(INI.format(T=T, solver=solver, solver_params=solver_params, eta=eta,
                           control=control))
    dcore_pre("dmft.ini")
    dcore("dmft.ini")


def test_sigma_w(tmp_path, monkeypatch):
    # With eta = pi*T, omega + i*eta at omega = 0 is the lowest Matsubara frequency.
    # Without bath, the self-energy does not depend on the DMFT iteration.
    _prepare(tmp_path, monkeypatch)
    with np.load("square_2orb_sigma_iw.npz") as f:
        sigma_iw = {key: f[key] for key in f if key.startswith("data")}
    h5 = open("square_2orb.out.h5", "rb").read()

    dcore_anacont("dmft.ini")

    with np.load("post/sigma_w.npz") as sigma_w:
        np.testing.assert_allclose(sigma_w["omega"], np.linspace(-6, 6, 21), atol=1e-12)
        assert {key for key in sigma_w if key.startswith("data")} == set(sigma_iw)
        for key, data in sigma_iw.items():
            assert sigma_w[key].shape == (21, 2, 2)
            assert abs(data[200]).max() > 0.1
            np.testing.assert_allclose(sigma_w[key][10], data[200], atol=1e-4)
    assert open("square_2orb.out.h5", "rb").read() == h5   # the results of dcore are not changed

    dcore_spectrum("dmft.ini")
    assert os.path.exists("post/akw.dat")


def test_solver_without_real_frequency(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, solver="null", solver_params="")
    with pytest.raises(SystemExit, match="real-frequency"):
        dcore_anacont("dmft.ini")


def test_eta_must_be_positive(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch, eta=0.0)
    with pytest.raises(SystemExit, match="eta"):
        dcore_anacont("dmft.ini")


def test_missing_output_of_dcore(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch)
    os.remove("square_2orb.out.h5")
    with pytest.raises(SystemExit, match="square_2orb.out.h5"):
        dcore_anacont("dmft.ini")
    assert not os.path.exists("square_2orb.out.h5")


def test_solver_does_not_return_sigma_w(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch)
    monkeypatch.setattr(ScipySolver, "get_Sigma_w", lambda self: None)
    with pytest.raises(SystemExit, match="real-frequency"):
        dcore_anacont("dmft.ini")


def _anacont_with_asymmetric_solver(monkeypatch):
    """Self-energy obtained when the solver returns a result that breaks the symmetry, and the original one"""
    dcore_anacont("dmft.ini")
    with np.load("post/sigma_w.npz") as f:
        original = {key: f[key] for key in f if key.startswith("data")}
    get_Sigma_w = ScipySolver.get_Sigma_w

    def asymmetric(self):
        sigma_w = get_Sigma_w(self).copy()
        sigma_w["up"].data[:, 0, 0] += 0.4
        return sigma_w

    monkeypatch.setattr(ScipySolver, "get_Sigma_w", asymmetric)
    dcore_anacont("dmft.ini")
    with np.load("post/sigma_w.npz") as f:
        return {key: f[key] for key in f if key.startswith("data")}, original


def _shift(up0, up1, down0, down1):
    return {"data0": np.diag([up0, up1]), "data1": np.diag([down0, down1])}


def test_mesh(tmp_path, monkeypatch):
    # The self-energy on another mesh agrees at the common frequencies
    _prepare(tmp_path, monkeypatch, eta=0.1)
    results = []
    for omega_max, n in [(6.0, 21), (3.0, 11)]:
        with open("dmft.ini") as f:
            ini = f.read()
        with open("mesh.ini", "w") as f:
            f.write(ini.replace("omega_min = -6.0", f"omega_min = {-omega_max}")
                    .replace("omega_max = 6.0", f"omega_max = {omega_max}").replace("Nomega = 21", f"Nomega = {n}"))
        dcore_anacont("mesh.ini")
        with np.load("post/sigma_w.npz") as f:
            results.append(f["data0"])
    # poles are on the atomic levels, and the self-energy is not symmetric in omega
    assert abs(results[0][5:16] - results[0][5:16][::-1]).max() > 0.1
    np.testing.assert_allclose(results[1], results[0][5:16], atol=1e-8)


def test_no_symmetrization(tmp_path, monkeypatch):
    _prepare(tmp_path, monkeypatch)
    sigma_w, original = _anacont_with_asymmetric_solver(monkeypatch)
    for key, shift in _shift(0.4, 0, 0, 0).items():
        np.testing.assert_allclose(sigma_w[key] - original[key], np.broadcast_to(shift, (21, 2, 2)), atol=1e-8)


def test_time_reversal(tmp_path, monkeypatch):
    # The self-energy is averaged over spins as in dcore
    _prepare(tmp_path, monkeypatch, control="time_reversal = True")
    sigma_w, original = _anacont_with_asymmetric_solver(monkeypatch)
    for key, shift in _shift(0.2, 0, 0.2, 0).items():
        np.testing.assert_allclose(sigma_w[key] - original[key], np.broadcast_to(shift, (21, 2, 2)), atol=1e-8)


def test_symmetry_generators(tmp_path, monkeypatch):
    # The two orbitals are exchanged by the generator
    with open(tmp_path / "gen.txt", "w") as f:
        for spin in range(2):
            for i, j in np.ndindex(2, 2):
                f.write(f"{spin} {i} {j} {float(i != j)} 0.0\n")
    _prepare(tmp_path, monkeypatch, control="symmetry_generators = [(0, 'gen.txt')]")
    sigma_w, original = _anacont_with_asymmetric_solver(monkeypatch)
    for key, shift in _shift(0.2, 0.2, 0, 0).items():
        np.testing.assert_allclose(sigma_w[key] - original[key], np.broadcast_to(shift, (21, 2, 2)), atol=1e-8)


def test_symmetry_generators_of_shells(tmp_path):
    # A generator is applied only to the shell for which it is given
    path = tmp_path / "gen.txt"
    with open(path, "w") as f:
        for spin in range(2):
            for i, j in np.ndindex(2, 2):
                f.write(f"{spin} {i} {j} {float(i != j)} 0.0\n")
    generators = _load_symm_generators(f"[(1, '{path}')]", False, [3, 2])
    assert [len(g) for g in generators] == [0, 1]
    np.testing.assert_array_equal(generators[1][0]["up"], [[0, 1], [1, 0]])
