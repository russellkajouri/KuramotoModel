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

from kuramoto_model.model import derivative, _derivative_reference
from kuramoto_model.model import rk4_step

def test_two_oscillators():
    # phi = (0, pi/2): sin(pi/2 - 0) = 1, sin(0 - pi/2) = -1, n - 1 = 1
    d = derivative(np.array([0, np.pi / 2]), np.array([1.0, 2.0]), coupling=3.0)
    np.testing.assert_allclose(d, [1 + 3, 2 - 3])

def test_no_coupling_gives_intrinsic_frequencies():
    omega = np.array([0.5, -1.0, 2.0])
    np.testing.assert_allclose(derivative(np.array([0.1, 2.0, 4.0]), omega, 0.0), omega)

def test_uncoupled_rotation_is_exact():
    phi, omega = np.array([0.0, 1.0]), np.array([2.0, -0.5])
    for _ in range(100):
        phi = rk4_step(phi, omega, 0.0, 0.01)
    np.testing.assert_allclose(phi, [0.0, 1.0] + omega * 1.0, atol=1e-12)

def test_rk4_is_fourth_order():
    rng = np.random.default_rng(1)
    phi0, omega = rng.uniform(-np.pi, np.pi, 8), rng.normal(0, 1, 8)

    def solve(dt):
        phi = phi0.copy()
        for _ in range(round(1.0 / dt)):
            phi = rk4_step(phi, omega, 1.5, dt)
        return phi

    ref = solve(0.001)
    e1 = np.abs(solve(0.04) - ref).max()
    e2 = np.abs(solve(0.02) - ref).max()
    assert 13 < e1 / e2 < 19

def test_fast_derivative_equals_reference():
    rng = np.random.default_rng(2)
    phases, omega = rng.uniform(-np.pi, np.pi, 50), rng.normal(0, 1, 50)
    np.testing.assert_allclose(derivative(phases, omega, 1.3),
                               _derivative_reference(phases,
                                                     omega,
                                                     1.3),
                                                     atol=1e-12)

def test_reference_equals_derivative_for_matrix():
    rng = np.random.default_rng(2)
    phases, omega = rng.uniform(-np.pi, np.pi, 20), rng.normal(0, 1, 20)
    matrix = rng.uniform(0, 2, (20, 20))
    np.testing.assert_allclose(_derivative_reference(phases, omega, matrix),
                               derivative(phases, omega, matrix), atol=1e-12)
