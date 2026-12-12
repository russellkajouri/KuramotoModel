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

from kuramoto_model.analysis import order_parameter


def test_equal_phases_give_r_one():
    r, psi = order_parameter(np.full(10, 0.7))
    assert r == pytest.approx(1.0)
    assert psi == pytest.approx(0.7)


def test_evenly_spread_phases_give_r_zero():
    r, _ = order_parameter(np.linspace(0, 2 * np.pi, 8, endpoint=False))
    assert r == pytest.approx(0.0, abs=1e-12)


def test_two_opposite_groups_cancel():
    r, _ = order_parameter([0.0, 0.0, np.pi, np.pi])
    assert r == pytest.approx(0.0, abs=1e-12)


def test_time_series_gives_one_value_per_time():
    phases = np.array([np.zeros(4), [0, np.pi, 0, np.pi]])
    r, _ = order_parameter(phases)
    np.testing.assert_allclose(r, [1.0, 0.0], atol=1e-12)