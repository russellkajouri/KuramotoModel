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

from kuramoto_model.model import RunResult


def make_result(r):
    r = np.asarray(r, dtype=float)
    return RunResult(coupling=1.0, dt=0.01,
                     time=np.arange(r.size, dtype=float),
                     r=r,
                     psi=np.zeros(r.size))


def test_mean_r_discards_the_first_part():
    result = make_result([0.0, 0.0, 1.0, 1.0])
    assert result.mean_r() == pytest.approx(1.0)          # second half only
    assert result.mean_r(discard=0) == pytest.approx(0.5) # everything

@pytest.mark.parametrize("discard", [-0.1, 1.0, 2.0])
def test_mean_r_rejects_bad_discard(discard):
    with pytest.raises(ValueError):
        make_result([0.5, 0.5]).mean_r(discard)
