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
from numpy.typing import ArrayLike


def order_parameter(phases: ArrayLike) -> tuple[float | np.ndarray, float | np.ndarray]:
    """
    Kuramoto order parameter r * exp(i*psi) = (1/N) * sum_j exp(i*phi_j).

    Args:
        phases: phases of all oscillators (radians), shape (n,).
            A 2D array of shape (times, n) gives one value per time.

    Returns:
        r: degree of synchronization, 0 (incoherent) to 1 (all phases equal).
        psi: average phase, in (-pi, pi].
    """
    z = np.exp(1j * np.asarray(phases, dtype=float)).mean(axis=-1)
    return np.abs(z), np.angle(z)