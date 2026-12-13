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


@pytest.mark.parametrize("matrix", [False, True])
def test_restart_matches_uninterrupted_run(tmp_path, matrix):
    n = 20
    coupling = np.random.default_rng(3).uniform(0, 2, (n, n)) if matrix else 1.5

    reference = Kuramoto(n=n, coupling=coupling, seed=1)
    reference.run(steps=200, dt=0.01)

    model = Kuramoto(n=n, coupling=coupling, seed=1)
    model.run(steps=100, dt=0.01)
    model.save_state(tmp_path / "state.npz")
    restored = Kuramoto.load_state(tmp_path / "state.npz")
    restored.run(steps=100, dt=0.01)

    np.testing.assert_array_equal(restored.phases, reference.phases)
    np.testing.assert_array_equal(restored.frequencies, reference.frequencies)
    np.testing.assert_array_equal(restored.coupling, reference.coupling)
    assert restored.time == pytest.approx(reference.time)


def test_checkpoint_keeps_changed_coupling(tmp_path):
    model = Kuramoto(n=5, coupling=1.0, seed=1)
    model.coupling = 3.0
    model.save_state(tmp_path / "state.npz")
    assert Kuramoto.load_state(tmp_path / "state.npz").coupling == 3.0
