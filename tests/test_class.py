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

from kuramoto_model.model import Kuramoto


def test_same_seed_same_start():
    a, b = Kuramoto(n=10, seed=3), Kuramoto(n=10, seed=3)
    np.testing.assert_array_equal(a.phases, b.phases)


def test_model_copies_user_arrays():
    omega = np.ones(5)
    model = Kuramoto(n=5, frequencies=omega, seed=1)
    omega[0] = 100
    assert model.frequencies[0] == 1


def test_step_advances_time():
    model = Kuramoto(n=5, coupling=0.0, seed=1)
    start = model.phases
    model.step(0.1)
    assert model.time == pytest.approx(0.1)
    np.testing.assert_allclose(model.phases, start + 0.1 * model.frequencies)


@pytest.mark.parametrize("kwargs", [
    {"n": 1},
    {"n": 2.5},
    {"n": 5, "coupling": -1},
    {"n": 5, "phases": [0, 1]},
    {"n": 5, "frequencies": [0, 1, 2, 3, np.nan]},
])
def test_invalid_input_raises(kwargs):
    with pytest.raises(ValueError):
        Kuramoto(**kwargs)
