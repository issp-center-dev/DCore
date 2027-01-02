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
chi_loc with the HPhi solver: the pair-excitation runs use the same MPI ranks per HPhi run and the
same OpenMP settings as the eigenvalue step (runs without HPhi).
"""
import numpy
import pytest

import dcore.impurity_solvers.hphi as hphi_module
from dcore.impurity_solvers.hphi import HPhiSolver


@pytest.mark.parametrize("mpirun, params, launcher, n_threads", [
    ("mpirun -np 4", {'n_procs_per_hphi': 4, 'omp_num_threads': 2}, ["mpirun", "-np", "4"], '2'),
    ("mpirun -np 4", {'omp_num_threads': 3, 'exct_weight_threshold': 1e-6}, [], '3'),
    # rank count not parsable: the same launcher as the eigenvalue step
    ("srun", {'omp_num_threads': 1}, ["srun"], '1'),
])
def test_chiloc_runs_use_eigen_layout(monkeypatch, mpirun, params, launcher, n_threads):
    captured = {}
    monkeypatch.setattr(HPhiSolver, "solve", lambda self, rot, mpirun_command, params_kw: None)

    def fake_chiloc_pair(n_orb, beta, num_wb, exct, path, **kwargs):
        captured.update(kwargs)
        return {}
    monkeypatch.setattr(hphi_module, "calc_chiloc_pair", fake_chiloc_pair)

    norb = 1
    gf_struct = {'up': list(range(norb)), 'down': list(range(norb))}
    sol = HPhiSolver(10.0, gf_struct, numpy.zeros((2 * norb,) * 4), 10)
    p = dict(params, exec_path='true', n_bath=1, exct=4, only_chiloc=True)
    sol.calc_Xloc_ph(None, mpirun, 0, 2, p)
    assert captured['launcher'] == launcher
    assert captured['env']['OMP_NUM_THREADS'] == n_threads
    assert captured['env']['OMP_WAIT_POLICY'] in ('PASSIVE', 'ACTIVE')
    assert captured['exct_max'] == 4 ** 2                      # 1 orbital + 1 bath site
    assert captured['weight_threshold'] == params.get('exct_weight_threshold', 1e-3)


@pytest.mark.parametrize("window", [0.0, -0.1, float("nan"), float("inf")])
def test_chiloc_window_validation(monkeypatch, window):
    def solve(self, rot, mpirun_command, params_kw):
        raise AssertionError("chiloc_window must be checked before solve()")
    monkeypatch.setattr(HPhiSolver, "solve", solve)
    gf_struct = {'up': [0], 'down': [0]}
    sol = HPhiSolver(10.0, gf_struct, numpy.zeros((2,) * 4), 10)
    p = dict(exec_path='true', n_bath=1, exct=4, only_chiloc=True, chiloc_window=window)
    with pytest.raises(ValueError):
        sol.calc_Xloc_ph(None, "mpirun -np 1", 0, 2, p)
    with pytest.raises(ValueError):
        hphi_module.calc_chiloc_pair(1, 10.0, 2, 4, 'true', window=window)


@pytest.mark.parametrize("energies, beta, window, exct_max, expected", [
    ([0.0, 0.0], 10.0, 0.1, 16, [0, 1]),                 # cut inside the ground multiplet
    ([0.0, 0.5, 2.0], 10.0, 0.1, 16, []),                # the state near the cutoff has no weight
    ([0.0, 0.5, 1.0], 1.0, 0.6, 16, [1, 2]),             # high temperature, wide window
    ([0.0, 0.0, 0.5, 1.0], 1.0, 0.6, 4, []),             # all states computed
    ([0.0, 0.0], 10.0, 0.1, None, []),                   # dimension not given
    ([], 10.0, 0.1, 16, []),
    ([0.0, 0.5, 1.0], 1.0, 0.5, 16, [2]),                # E_n + window == E_last is not within
])
def test_chiloc_window_completeness(capsys, energies, beta, window, exct_max, expected):
    from dcore.impurity_solvers.hphi_spectrum import warn_if_chiloc_window_incomplete
    assert warn_if_chiloc_window_incomplete(energies, beta, window, exct_max) == expected
    err = capsys.readouterr().err
    assert ("may be too small for 'chiloc_window'" in err) == bool(expected)
    assert ("Increase 'exct'" in err) == bool(expected)


def test_chiloc_window_completeness_threshold(capsys):
    from dcore.impurity_solvers.hphi_spectrum import warn_if_chiloc_window_incomplete
    e = [0.0, 0.5, 1.0]             # weights 1, e^-5 = 6.7e-3, e^-10 = 4.5e-5 at beta = 10
    assert warn_if_chiloc_window_incomplete(e, 10.0, 0.6, 16) == [1]
    assert warn_if_chiloc_window_incomplete(e, 10.0, 0.6, 16, weight_threshold=1e-5) == [1, 2]
    assert warn_if_chiloc_window_incomplete(e, 10.0, 0.6, 16, weight_threshold=1e-2) == []


def test_chiloc_keys():
    from itertools import product
    from dcore.impurity_solvers.hphi_spectrum import chiloc_keys
    n_orb = 2
    spin = lambda f: f // n_orb
    allkeys = set(product(range(2 * n_orb), repeat=4))
    assert set(chiloc_keys(n_orb, spin_conserve=False)) == allkeys
    assert set(chiloc_keys(n_orb)) == {k for k in allkeys if spin(k[0]) + spin(k[3]) == spin(k[1]) + spin(k[2])}


@pytest.mark.parametrize("gf_struct, spin_conserve", [
    ({'up': [0], 'down': [0]}, True),
    ({'ud': [0, 1]}, False),            # spin-orbit coupling
])
def test_chiloc_spin_conserve(monkeypatch, gf_struct, spin_conserve):
    captured = {}
    monkeypatch.setattr(HPhiSolver, "solve", lambda self, rot, mpirun_command, params_kw: None)

    def fake_chiloc_pair(n_orb, beta, num_wb, exct, path, **kwargs):
        captured.update(kwargs)
        return {}
    monkeypatch.setattr(hphi_module, "calc_chiloc_pair", fake_chiloc_pair)
    sol = HPhiSolver(10.0, gf_struct, numpy.zeros((2,) * 4), 10)
    sol.calc_Xloc_ph(None, "mpirun -np 1", 0, 2, dict(exec_path='true', n_bath=1, exct=4, only_chiloc=True))
    assert captured['spin_conserve'] is spin_conserve

