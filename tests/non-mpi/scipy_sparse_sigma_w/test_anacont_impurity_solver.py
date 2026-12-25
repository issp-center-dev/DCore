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


def _prepare(tmp_path, monkeypatch, solver="scipy/sparse", solver_params="n_bath{int} = 0", eta=np.pi * T):
    shutil.copy(os.path.join(os.path.dirname(__file__), "../w90_two_orb/square_2orb_hr.dat"), tmp_path)
    monkeypatch.chdir(tmp_path)
    with open("dmft.ini", "w") as f:
        f.write(INI.format(T=T, solver=solver, solver_params=solver_params, eta=eta))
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
