#
# Copyright (C) 2023-2026 Russell Kajouri
#
# This file is part of kuramoto-model.
#
# kuramoto-model is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# kuramoto-model is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# SPDX-License-Identifier: GPL-3.0-or-later
#


import numpy as np
import pytest

from kuramoto_model import Kuramoto
from kuramoto_model.model import RunResult, derivative


def test_no_phases_by_default():
    result = Kuramoto(n=10, coupling=1.0, seed=1).run(steps=20, dt=0.01)
    assert result.phases is None and result.inst_frequencies is None


def test_recorded_shapes_and_values():
    model = Kuramoto(n=10, coupling=1.0, seed=1)
    result = model.run(steps=25, dt=0.01, record_every=10, record_phases=True)
    assert result.phases.shape == (len(result.time), 10)       # steps 0, 10, 20, 25
    assert result.inst_frequencies.shape == result.phases.shape
    np.testing.assert_allclose(result.phases[-1], model.phases)
    np.testing.assert_allclose(result.inst_frequencies[-1],
                               derivative(model.phases, model.frequencies, model.coupling))


def test_uncoupled_frequencies_are_natural():
    model = Kuramoto(n=10, coupling=0.0, seed=1)
    result = model.run(steps=10, dt=0.01, record_phases=True)
    np.testing.assert_allclose(result.inst_frequencies,
                               np.broadcast_to(model.frequencies, result.phases.shape))


@pytest.mark.parametrize("record_phases", [True, False])
def test_save_load_roundtrip(tmp_path, record_phases):
    K = np.random.default_rng(0).uniform(0, 2, (6, 6))
    result = Kuramoto(n=6, coupling=K, seed=1).run(steps=30, dt=0.01,
                                                    record_phases=record_phases)
    result.save(tmp_path / "run.npz")
    loaded = RunResult.load(tmp_path / "run.npz")
    np.testing.assert_array_equal(loaded.r, result.r)
    np.testing.assert_array_equal(loaded.coupling, result.coupling)
    if record_phases:
        np.testing.assert_array_equal(loaded.phases, result.phases)
        np.testing.assert_array_equal(loaded.inst_frequencies, result.inst_frequencies)
    else:
        assert loaded.phases is None