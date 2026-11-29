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
"""OpenMP settings of the HPhi subprocesses (runs without HPhi)."""
import os
from concurrent.futures import ProcessPoolExecutor

import pytest

from dcore.impurity_solvers.hphi_spectrum import omp_env, available_cores, _set_environ


def test_omp_env(monkeypatch):
    monkeypatch.delenv('OMP_NUM_THREADS', raising=False)
    monkeypatch.delenv('OMP_WAIT_POLICY', raising=False)
    # default: available cores divided by the number of HPhi processes run at the same time
    env = omp_env(2)
    assert env['OMP_NUM_THREADS'] == str(max(1, available_cores() // 2))
    assert env['OMP_WAIT_POLICY'] == 'PASSIVE'
    assert omp_env(10 ** 6)['OMP_NUM_THREADS'] == '1'
    # unknown number of processes: OMP_NUM_THREADS is not set
    assert 'OMP_NUM_THREADS' not in omp_env(None)
    # the environment is respected
    monkeypatch.setenv('OMP_NUM_THREADS', '3')
    monkeypatch.setenv('OMP_WAIT_POLICY', 'ACTIVE')
    env = omp_env(2)
    assert env['OMP_NUM_THREADS'] == '3' and env['OMP_WAIT_POLICY'] == 'ACTIVE'
    # the solver parameter has the highest priority
    assert omp_env(2, omp_num_threads=5)['OMP_NUM_THREADS'] == '5'
    assert omp_env(None, omp_num_threads=5)['OMP_NUM_THREADS'] == '5'
    with pytest.raises(ValueError):
        omp_env(2, omp_num_threads=0)


def _get_omp_num_threads(_):
    return os.environ.get('OMP_NUM_THREADS')


def test_worker_environment(monkeypatch):
    # the environment is passed to the worker processes that start the HPhi runs
    monkeypatch.setenv('OMP_NUM_THREADS', '7')
    env = dict(os.environ, OMP_NUM_THREADS='2')
    with ProcessPoolExecutor(max_workers=2, initializer=_set_environ, initargs=(env,)) as executor:
        assert list(executor.map(_get_omp_num_threads, range(4))) == ['2'] * 4
    with ProcessPoolExecutor(max_workers=2, initializer=_set_environ, initargs=(None,)) as executor:
        assert list(executor.map(_get_omp_num_threads, range(4))) == ['7'] * 4
