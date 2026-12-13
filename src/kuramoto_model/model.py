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

from dataclasses import dataclass
from numpy.typing import ArrayLike, NDArray

from kuramoto_model.analysis import order_parameter

def _derivative_reference(phases: ArrayLike,
               frequencies: ArrayLike,
               coupling: float) -> NDArray[np.float64]:
    """
    Angular velocity of every oscillator for all-to-all coupling.

    Computes the right-hand side of the Kuramoto model,

        dphi_i/dt = omega_i + K / (n - 1) * sum_j sin(phi_j - phi_i),

    where the sum runs over all oscillators (the term j = i is zero).

    Args:
        phases: phases phi_i of all oscillators (radians), length n >= 2.
        frequencies: intrinsic frequencies omega_i, length n.
        coupling: coupling strength K.

    Returns:
        dphi_i/dt of every oscillator, as a new array of length n.

    Raises:
        ValueError: if there are fewer than 2 oscillators, or
        if phases and frequencies have different lengths.

    Example:
        >>> derivative([0.0, np.pi / 2], [1.0, 2.0], coupling=3.0)
        array([ 4., -1.])
    """
    phase_array = np.asarray(phases, dtype=float)
    frequency_array = np.asarray(frequencies, dtype=float)
    n = phase_array.size
    if n < 2:
        raise ValueError(f"need at least 2 oscillators, got {n}")
    if frequency_array.size != n:
        raise ValueError(f"got {n} phases but " + \
                         f"{frequency_array.size} frequencies")

	# diff[i, j] = phi_j - phi_i
    diff = phase_array[None, :] - phase_array[:, None]
    return frequency_array + coupling / (n - 1) * np.sin(diff).sum(axis=1)

def derivative(phases: ArrayLike,
               frequencies: ArrayLike,
               coupling: float) -> NDArray[np.float64]:
    """
    Angular velocity of every oscillator for all-to-all coupling.

    Computes the right-hand side of the Kuramoto model,
    Uses sum_j sin(phi_j - phi_i) = cos(phi_i) * S - sin(phi_i) * C
    with S = sum_j sin(phi_j) and C = sum_j cos(phi_j), so the cost grows
    linearly with n.
    where the sum runs over all oscillators (the term j = i is zero).

    Args:
        phases: phases phi_i of all oscillators (radians), length n >= 2.
        frequencies: intrinsic frequencies omega_i, length n.
        coupling: coupling strength K.

    Returns:
        dphi_i/dt of every oscillator, as a new array of length n.

    Raises:
        ValueError: if there are fewer than 2 oscillators, or
        if phases and frequencies have different lengths.

    """
    phase_array = np.asarray(phases, dtype=float)
    frequency_array = np.asarray(frequencies, dtype=float)
    n = phase_array.size
    if n < 2:
        raise ValueError(f"need at least 2 oscillators, got {n}")
    if frequency_array.size != n:
        raise ValueError(f"got {n} phases but " + \
                         f"{frequency_array.size} frequencies")

    sin_phi, cos_phi = np.sin(phase_array), np.cos(phase_array)
    coupling_sum = cos_phi * sin_phi.sum() - sin_phi * cos_phi.sum()
    return frequency_array + coupling / (n - 1) * coupling_sum

def rk4_step(
    phases: ArrayLike,
    frequencies: ArrayLike,
    coupling: float,
    dt: float)-> NDArray[np.float64]:
    """
    Advances all phases by one 4th-order Runge-Kutta step.

    Args:
        phases: phases of all oscillators at time t.
        frequencies: intrinsic frequencies.
        coupling: coupling strength K.
        dt: time step.

    Returns:
        The phases at time t + dt, as a new array.
    """
    phases = np.asarray(phases, dtype=float)
    frequencies = np.asarray(frequencies, dtype=float)

    k1 = derivative(phases, frequencies, coupling)
    k2 = derivative(phases + 0.5 * dt * k1, frequencies, coupling)
    k3 = derivative(phases + 0.5 * dt * k2, frequencies, coupling)
    k4 = derivative(phases + dt * k3, frequencies, coupling)

    return phases + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)

class Kuramoto:
    """
    A population of n coupled phase oscillators with all-to-all coupling.

    Args:
        n: number of oscillators (>= 2).
        coupling: coupling strength K (>= 0).
        frequencies: intrinsic frequencies; by default drawn from a
            standard Gaussian.
        phases: initial phases; by default uniform in [-pi, pi).
        seed: seed for the random initial values. None gives different
            values each time; an integer makes the run reproducible.
    """
    def __init__(self,
                 n: int,
                 coupling: float = 1.0,
                 frequencies: ArrayLike | None = None,
                 phases: ArrayLike | None = None,
                 seed: int | None = None):

        if int(n) != n or n < 2:
            raise ValueError(f"n must be an integer >= 2, got {n}")
        if coupling < 0:
            raise ValueError("the coupling must not be negative")

        self.n = int(n)
        self.time = 0.0
        self.coupling = float(coupling)

        rng = np.random.default_rng(seed)
        if frequencies is None:
            frequencies = rng.normal(0, 1, self.n)
        if phases is None:
            phases = rng.uniform(-np.pi, np.pi, self.n)

        self.frequencies = self._check_vector(frequencies, "frequencies")
        self.phases = self._check_vector(phases, "phases")

    def _check_vector(self, values: ArrayLike,
                      name: str) -> NDArray[np.float64]:
        """
        Returns a copy of values as a float array,
        after checking length and finiteness.
        """
        values = np.array(values, dtype=float).ravel()
        if values.size != self.n:
            raise ValueError(
                f"{name} must have {self.n} values, got {values.size}")
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{name} must be finite numbers")
        return values

    def step(self, dt: float) -> None:
        """
        Advances all phases by one Runge-Kutta step of size dt.
        """
        if dt <= 0:
            raise ValueError(f"dt must be positive, got {dt}")
        self.phases = rk4_step(self.phases,
                               self.frequencies,
                               self.coupling,
                               dt)
        self.time += dt

    def run(self, steps: int,
            dt: float = 0.01,
            record_every: int = 10) -> RunResult:
        """
        Integrates the model for 'steps' Runge-Kutta steps.

        Args:
            steps: number of time steps.
            dt: time step.
            record_every: record the order parameter every this many steps
                (the first and the last step are always recorded).

        Returns:
            RunResult with the recorded times, r and psi.
        """
        if steps < 0:
            raise ValueError(f"steps must not be negative, got {steps}")
        if record_every < 1:
            raise ValueError(f"record_every must be at least 1, got {record_every}")

        times, rs, psis = [], [], []
        for i in range(steps + 1):
            if i % record_every == 0 or i == steps:
                r, psi = order_parameter(self.phases)
                times.append(self.time)
                rs.append(r)
                psis.append(psi)
            if i < steps:
                self.step(dt)

        return RunResult(coupling=self.coupling, dt=dt,
                         time=np.array(times), r=np.array(rs), psi=np.array(psis))

@dataclass
class RunResult:
    """
    What Kuramoto.run() returns.

    Attributes:
        coupling: coupling strength K during the run.
        dt: time step.
        time: times at which the order parameter was recorded.
        r: order parameter r at those times.
        psi: average phase at those times.
    """
    coupling: float
    dt: float
    time: NDArray[np.float64]
    r: NDArray[np.float64]
    psi: NDArray[np.float64]

    def mean_r(self, discard: float = 0.5) -> float:
        """
        Time average of r, ignoring the first fraction 'discard' of the
        recorded values (the transient before the stationary state).

        Args:
            discard: fraction between 0 (use everything) and 1 (exclusive).
        """
        if not 0 <= discard < 1:
            raise ValueError(f"discard must be in [0, 1), got {discard}")
        start = int(len(self.r) * discard)
        return float(np.mean(self.r[start:]))
