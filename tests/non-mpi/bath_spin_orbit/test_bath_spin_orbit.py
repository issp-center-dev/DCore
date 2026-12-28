"""
Self-energy of the pomerol and HPhi solvers with bath sites.

The executables are replaced by the exact Green's function of the one-body Hamiltonian written by the solver.
Without interactions the self-energy must then vanish, whatever the bath parameters are.
For one orbital the bath can represent the hybridization function, so that the impurity Green's function
must also agree with the input G0.
"""
import sys

import numpy as np
import pytest

from dcore._dispatcher import GfImFreq
from dcore.impurity_solvers import hphi, hphi_spectrum, pomerol, scipy_sparse
from dcore.tools import make_block_gf

BETA = 5.0
N_IW = 200
IW = 1j * (2 * np.arange(-N_IW, N_IW) + 1) * np.pi / BETA


def _gf_imp(h0, imp):
    """Green's function of h0 for the orbitals imp at the positive frequencies: [i, j, iw]"""
    g = np.linalg.inv(IW[N_IW:, None, None] * np.eye(len(h0)) - h0)
    return g[:, imp][:, :, imp].transpose(1, 2, 0)


def _run_pomerol(monkeypatch, sol, n_bath, spin_orbit):
    n_flavors = 2 * sol.n_orb

    def launch(_mpirun, command, output_f, **_kwargs):
        if command[-1] == "--version":
            print("pomerol2dcore version 1.5", file=output_f)
            return
        params = dict(line.split(" = ") for line in open("pomerol.in").read().splitlines())
        assert int(params["n_bath"]) == n_bath
        assert int(params["flag_spin_conserve"]) == (not spin_orbit)
        data = np.loadtxt("h0.in", ndmin=2)
        h0 = np.zeros((n_flavors + 2 * n_bath,) * 2, dtype=complex)
        h0[data[:, 0].astype(int), data[:, 1].astype(int)] = data[:, 2] + 1j * data[:, 3]
        g = _gf_imp(h0, np.arange(n_flavors))
        if not spin_orbit:
            n = sol.n_orb
            g = np.array([g[:n, :n], g[n:, n:]])
        np.savetxt("gf.dat", g.reshape(-1, 1).view(float))

    monkeypatch.setattr(pomerol, "launch_mpi_subprocesses", launch)
    sol.solve(None, "", {"exec_path": sys.executable, "n_bath": n_bath})


def _run_hphi(monkeypatch, sol, n_bath, spin_orbit):
    n_site = sol.n_orb + n_bath

    def green(p_common, **_kwargs):
        rows = np.array([line.split() for line in open("trans.def") if len(line.split()) == 6], dtype=float)
        i1, s1, i2, s2 = rows[:, :4].astype(int).T
        h0 = np.zeros((2 * n_site,) * 2, dtype=complex)
        h0[2 * i1 + s1, 2 * i2 + s2] = -(rows[:, 4] + 1j * rows[:, 5])
        n = sol.n_orb
        return _gf_imp(h0, np.arange(2 * n)).reshape(n, 2, n, 2, 1, N_IW)

    monkeypatch.setattr(hphi, "launch_mpi_subprocesses", lambda *args, **kwargs: None)
    monkeypatch.setattr(hphi, "warn_if_exct_truncates_thermal_trace", lambda *args, **kwargs: None)
    monkeypatch.setattr(hphi, "calc_one_body_green_core_parallel", green)
    sol.solve(None, "mpirun -np 1", {"exec_path": sys.executable, "n_bath": n_bath})


@pytest.mark.parametrize("spin_orbit", [False, True])
@pytest.mark.parametrize("n_bath", [0, 1, 2])
@pytest.mark.parametrize("n_orb", [1, 2])
@pytest.mark.parametrize("solver, run", [(pomerol.PomerolSolver, _run_pomerol), (hphi.HPhiSolver, _run_hphi)])
def test_noninteracting(tmp_path, monkeypatch, solver, run, n_orb, n_bath, spin_orbit):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("DCORE_HPHI_BRAKET", raising=False)
    monkeypatch.delenv("DCORE_HPHI_CANONICAL_SECTORS", raising=False)
    n = 2 * n_orb
    level = np.diag(-0.8 + 0.3 * np.arange(n)).astype(complex)
    if spin_orbit:
        level[0, n_orb], level[n_orb, 0] = 0.2 - 0.3j, 0.2 + 0.3j
    # all the levels hybridize with different strengths
    delta = sum(np.diag(v ** 2 * (1 + 0.2 * np.arange(n))) / (IW[:, None, None] - e)
                for v, e in [(0.6, -0.7), (0.4, 0.9)][:n_bath])
    if spin_orbit:
        # mix the spins so that Delta is not symmetric: Delta_{ab} != Delta_{ba}
        rot = np.kron([[0.8, 0.6j], [0.6j, 0.8]], np.eye(n_orb))
        delta = rot @ delta @ rot.conj().T if n_bath else delta
    g0 = np.linalg.inv(IW[:, None, None] * np.eye(n) - level - delta)

    if spin_orbit:
        blocks = {'ud': slice(0, n)}
    else:
        blocks = {'up': slice(0, n_orb), 'down': slice(n_orb, n)}
    gf_struct = {block: list(range(s.stop - s.start)) for block, s in blocks.items()}
    sol = solver(BETA, gf_struct, np.zeros((n,) * 4), N_IW)
    G0 = make_block_gf(GfImFreq, gf_struct, BETA, N_IW)
    for block, s in blocks.items():
        G0[block].data[...] = g0[:, s, s]
    sol.set_G0_iw(G0)
    run(monkeypatch, sol, n_bath, spin_orbit)

    for block, s in blocks.items():
        np.testing.assert_allclose(sol.get_Sigma_iw()[block].data, 0, atol=1e-9)
        if n_orb == 1:
            np.testing.assert_allclose(sol.get_Gimp_iw()[block].data, g0[:, s, s], atol=1e-4)


@pytest.mark.parametrize("n_bath", [0, 1, 2])
@pytest.mark.parametrize("n_orb", [1, 2])
def test_hphi_sectors_include_bath(tmp_path, monkeypatch, n_orb, n_bath):
    """The electron number of a sector (DCORE_HPHI_BRAKET=1) refers to all the sites including the bath."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DCORE_HPHI_BRAKET", "1")
    n = 2 * n_orb
    gf_struct = {'ud': list(range(n))}
    sol = hphi.HPhiSolver(BETA, gf_struct, np.zeros((n,) * 4), N_IW)
    G0 = make_block_gf(GfImFreq, gf_struct, BETA, N_IW)
    delta = 0.36 / (IW + 0.7) if n_bath else 0 * IW
    G0['ud'].data[...] = (1 / (IW + 0.8 - delta))[:, None, None] * np.eye(n)
    sol.set_G0_iw(G0)

    class Stop(Exception):
        pass

    def jobs(*args):
        assert args == (n_orb, 1, n_orb + n_bath)   # Ne = 1 is the first sector
        raise Stop

    monkeypatch.setattr(hphi, "launch_mpi_subprocesses", lambda *args, **kwargs: None)
    monkeypatch.setattr(hphi, "warn_if_exct_truncates_thermal_trace", lambda *args, **kwargs: None)
    monkeypatch.setattr(hphi, "read_eigenenergies", lambda *args: np.zeros(1))
    monkeypatch.setattr(hphi_spectrum, "check_eta", lambda *args: None)
    monkeypatch.setattr(hphi_spectrum, "_braket_ne_sector_jobs", jobs)
    with pytest.raises(Stop):
        # threshold 0: the eigenenergies above are not real, so do not select the sectors by them
        sol.solve(None, "mpirun -np 1", {"exec_path": sys.executable, "n_bath": n_bath,
                                         "canonical_sector_weight_threshold": 0.0})


@pytest.mark.parametrize("module, solver", [(pomerol, pomerol.PomerolSolver), (hphi, hphi.HPhiSolver),
                                            (scipy_sparse, scipy_sparse.ScipySolver)])
def test_fit_parameters(tmp_path, monkeypatch, module, solver):
    """The parameters of the bath fitting in the input file are passed to the fitting"""
    class Stop(Exception):
        pass

    def extract(*_args, **kwargs):
        assert {key: kwargs[key] for key in expected} == expected
        raise Stop

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(module, "extract_bath_params", extract)
    monkeypatch.setattr(pomerol, "check_version", lambda *_args: None)
    expected = {"fit_gtol": 1e-7, "fit_seed": 3, "n_fit": 20}
    gf_struct = {'up': [0], 'down': [0]}
    sol = solver(BETA, gf_struct, np.zeros((2,) * 4), N_IW)
    G0 = make_block_gf(GfImFreq, gf_struct, BETA, N_IW)
    for _, g in G0:
        g.data[...] = 1 / (IW[:, None, None] - 0.36 / (IW[:, None, None] - 0.5))
    sol.set_G0_iw(G0)
    with pytest.raises(Stop):
        sol.solve(None, "mpirun -np 1", {"exec_path": sys.executable, "n_bath": 1, **expected})
