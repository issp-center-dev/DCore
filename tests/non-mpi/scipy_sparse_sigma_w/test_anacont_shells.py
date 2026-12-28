"""
Order of the self-energies in seedname_sigma_iw.npz and post/sigma_w.npz, and the number of processes in dcore_anacont
"""
import os
import sys

import h5py
import numpy as np
import pytest

from dcore import dcore_anacont as module
from dcore import dmft_core
from dcore._dispatcher import MeshReFreq
from dcore._testing import mk_hr_square
from dcore.dcore import dcore
from dcore.dcore_pre import dcore_pre
from dcore.dcore_spectrum import _read_sigma_w
from dcore.impurity_solvers.scipy_sparse import ScipySolver
from dcore.mpi_command import default_mpi_command

T = 0.5
N_IW = 200
NORB = [1, 2]   # number of orbitals in each shell
INI = f"""
[model]
seedname = two_shells
lattice = wannier90
ncor = 2
norb = 1, 2
nelec = 3.0
kanamori = [(3.0, 0.0, 0.0), (4.0, 2.4, 0.8)]
spin_orbit = {{spin_orbit}}
local_potential_matrix = {{{{0: 'pot0.in', 1: 'pot1.in'}}}}
nk0 = 4
nk1 = 4
nk2 = 1

[system]
T = {T}
n_iw = {N_IW}
mu = 1.0
fix_mu = True

[impurity_solver]
name = scipy/sparse
n_bath{{{{int}}}} = 0

[control]
max_step = 1

[post.anacont]
solver = impurity_solver
omega_min = -6.0
omega_max = 6.0
Nomega = 21

[post.anacont.impurity_solver]
eta = {np.pi * T}
"""


def _run_dcore(tmp_path, monkeypatch, spin_orbit):
    """Two inequivalent shells in magnetic fields and with different numbers of orbitals"""
    monkeypatch.chdir(tmp_path)
    n_spin = 2 if spin_orbit else 1
    mk_hr_square(n_spin * sum(NORB), 0.2, "two_shells")
    for ish, norb in enumerate(NORB):
        with open(f"pot{ish}.in", "w") as f:
            for spin in range(2):
                for o in range(norb):
                    level = [-0.4, 0.3][spin] * (ish + 1) + 0.2 * o
                    i = o + norb * spin if spin_orbit else o
                    f.write(f"{0 if spin_orbit else spin} {i} {i} {level} 0.0\n")
    with open("dmft.ini", "w") as f:
        f.write(INI.format(spin_orbit=spin_orbit))
    dcore_pre("dmft.ini")
    dcore("dmft.ini")


def _load(filename, prefix="data"):
    with np.load(filename) as f:
        return {key: f[key] for key in f if key.startswith(prefix)}


@pytest.mark.parametrize("spin_orbit", [False, True])
def test_order(tmp_path, monkeypatch, spin_orbit):
    hf_all = []
    hf_dc = dmft_core.hf_dc

    def record(*args):
        hf_all.append(hf_dc(*args))
        return hf_all[-1]

    monkeypatch.setattr(dmft_core, "hf_dc", record)
    _run_dcore(tmp_path, monkeypatch, spin_orbit)
    module.dcore_anacont("dmft.ini")

    # the shell is the outer loop, and the spin block is the inner loop
    blocks = ["ud"] if spin_orbit else ["up", "down"]
    order = [(ish, block) for ish in range(len(NORB)) for block in blocks]
    with h5py.File("two_shells.out.h5", "r") as h5:
        group = h5["dmft_out"]["Sigma_iw"]["ite1"]
        sigma = [group[f"sh{ish}"][block]["data"][()] for ish, block in order]
    sigma = [s[..., 0] + 1j * s[..., 1] for s in sigma]
    for i in range(len(sigma)):
        for j in range(i):
            assert sigma[i].shape != sigma[j].shape or abs(sigma[i] - sigma[j]).max() > 0.1

    sigma_iw = _load("two_shells_sigma_iw.npz")
    sigma_w = _load("post/sigma_w.npz")
    assert set(sigma_iw) == set(sigma_w) == {f"data{i}" for i in range(len(order))}
    for i, s in enumerate(sigma):
        np.testing.assert_allclose(sigma_iw[f"data{i}"], s, atol=1e-10)
        # eta = pi*T: omega + i*eta at omega = 0 is the lowest Matsubara frequency
        np.testing.assert_allclose(sigma_w[f"data{i}"][10], s[N_IW], atol=1e-4)

    # Hartree-Fock terms, which are computed for each shell when the file is saved
    hf = _load("two_shells_sigma_iw.npz", "hartree_fock")
    assert set(hf) == {f"hartree_fock{i}" for i in range(len(order))}
    assert len(hf_all) == len(NORB)
    for i, (ish, block) in enumerate(order):
        assert hf[f"hartree_fock{i}"].shape == sigma[i].shape[1:]
        assert abs(hf[f"hartree_fock{i}"]).max() > 0.1
        np.testing.assert_array_equal(hf[f"hartree_fock{i}"], hf_all[ish][block])
    if not spin_orbit:
        assert abs(hf["hartree_fock0"] - hf["hartree_fock1"]).max() > 0.01
        assert abs(hf["hartree_fock2"] - hf["hartree_fock3"]).max() > 0.01

    # dcore_spectrum reads the file in the same order
    read = _read_sigma_w("post/sigma_w.npz", len(NORB), MeshReFreq(-6.0, 6.0, 21), blocks)
    for i, (ish, block) in enumerate(order):
        np.testing.assert_array_equal(read[ish][block].data, sigma_w[f"data{i}"])


@pytest.mark.parametrize("args, np_expected", [([], 1), (["--np", "2"], 2)])
def test_number_of_processes(tmp_path, monkeypatch, args, np_expected):
    _run_dcore(tmp_path, monkeypatch, False)
    commands = []
    solve = ScipySolver.solve

    def record(self, rot, mpirun_command, params_kw):
        commands.append(mpirun_command)
        return solve(self, rot, mpirun_command, params_kw)

    monkeypatch.setattr(ScipySolver, "solve", record)
    monkeypatch.setattr(sys, "argv", ["dcore_anacont", "dmft.ini"] + args)
    module.run()
    command = os.path.expandvars(default_mpi_command).replace("#", str(np_expected))
    assert commands == [command] * len(NORB)
