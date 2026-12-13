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

from __future__ import annotations
import numpy as np

from dataclasses import dataclass
from numpy.typing import ArrayLike, NDArray

from kuramoto_model.analysis import order_parameter

def _derivative_reference(
        phases: ArrayLike,
        frequencies: ArrayLike,
        coupling: float | NDArray[np.float64]) -> NDArray[np.float64]:
    """
    Angular velocity of every oscillator for all-to-all coupling.

    Computes the right-hand side of the Kuramoto model,

        dphi_i/dt = omega_i + K / (n - 1) * sum_j sin(phi_j - phi_i),

    where the sum runs over all oscillators (the term j = i is zero).

    Args:
        phases: phases phi_i of all oscillators (radians), length n >= 2.
        coupling: coupling strength K.
        frequencies: intrinsic frequencies omega_i, length n.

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
        raise ValueError(f"got {n} phases but "
                         f"{frequency_array.size} frequencies")

    # diff[i, j] = phi_j - phi_i
    diff = phase_array[None, :] - phase_array[:, None]
    if np.ndim(coupling) == 0:
        return frequency_array + coupling / (n - 1) * np.sin(diff).sum(axis=1)
    return frequency_array + (coupling * np.sin(diff)).sum(axis=1) / (n - 1)


def derivative(phases: ArrayLike,
               frequencies: ArrayLike,
               coupling: float | NDArray[np.float64]) -> NDArray[np.float64]:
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
    if np.ndim(coupling) == 0:
        coupling_sum = coupling * \
            (cos_phi * sin_phi.sum() - sin_phi * cos_phi.sum())
    else:
        coupling_sum = cos_phi * \
            (coupling @ sin_phi) - sin_phi * (coupling @ cos_phi)
    return frequency_array + coupling_sum / (n - 1)

def rk4_step(
    phases: ArrayLike,
    frequencies: ArrayLike,
    coupling: float | NDArray[np.float64],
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
        coupling: either one number K >= 0, used for every pair of oscillators
            (K_ij = K), or an (n, n) matrix whose element [i, j] is the strength
            with which oscillator j acts on oscillator i. The matrix does not
            have to be symmetric; its diagonal is ignored.
        frequencies: intrinsic frequencies; by default drawn from a
            standard Gaussian.
        phases: initial phases; by default uniform in [-pi, pi).
        seed: seed for the random initial values. None gives different
            values each time; an integer makes the run reproducible.
    """
    def __init__(self,
                 n: int,
                 coupling: float | ArrayLike = 1.0,
                 frequencies: ArrayLike | None = None,
                 phases: ArrayLike | None = None,
                 seed: int | None = None):

        if int(n) != n or n < 2:
            raise ValueError(f"n must be an integer >= 2, got {n}")

        self.n = int(n)
        self.time = 0.0
        if np.ndim(coupling) == 0:
            local_K = float(np.asarray(coupling, dtype=float))
            if np.isfinite(local_K) and local_K < 0:
                raise ValueError("the coupling must be a finite number >= 0"
                                 f", got {local_K}")
            self.coupling = local_K
        elif np.shape(coupling) == (self.n, self.n):
            matrix = np.array(coupling, dtype=float)
            if not np.all(np.isfinite(matrix)) or np.any(matrix < 0):
                raise ValueError("the coupling matrix must contain "
                                 "finite numbers >= 0")
            np.fill_diagonal(matrix, 0.0)
            self.coupling = matrix
        else:
            raise ValueError("the coupling must be a single number >= 0 "
                             f"or an ({self.n}, {self.n}) matrix")

        if seed is None or seed < 1:
            raise ValueError("the seed value must be positive "
                             "integer value > 0")
        rng = np.random.default_rng(seed)
        if frequencies is None: frequencies = rng.normal(0, 1, self.n)
        if phases is None: phases = rng.uniform(-np.pi, np.pi, self.n)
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

    def save_state(self, path: str) -> None:
        """
        Writes a checkpoint: everything needed to continue the simulation
        (n, coupling, natural frequencies, phases and time) to a compressed
        NumPy file (.npz). Continue with Kuramoto.load_state(path).
        """
        np.savez_compressed(path,
                            format_version=np.asarray(1),
                            n=np.asarray(self.n),
                            coupling=np.asarray(self.coupling, dtype=float),
                            frequencies=self.frequencies,
                            phases=self.phases,
                            time=np.asarray(self.time))

    @classmethod
    def load_state(cls, path: str) -> Kuramoto:
        """
        Restores a model from a checkpoint written by save_state(). Running
        the restored model gives the same result as never having stopped.
        """
        with np.load(path) as data:
            if int(data["format_version"]) != 1:
                raise ValueError(f"unknown checkpoint format in {path}")
            coupling = data["coupling"]
            model = cls(n=int(data["n"]),
                        coupling=float(coupling)
                            if coupling.ndim == 0 else coupling,
                        frequencies=data["frequencies"],
                        phases=data["phases"],
                        seed=1)  # not used: frequencies and phases are given
            model.time = float(data["time"])
        return model

    def run(self, steps: int,
            dt: float = 0.01,
            record_every: int = 10,
            record_phases: bool = False) -> RunResult:
        """
        Integrates the model for 'steps' Runge-Kutta steps.

        Args:
            steps: number of time steps.
            dt: time step.
            record_every: [10] record the order parameter every this many steps
                (the first and the last step are always recorded).
            record_phases: [False] also record the phase and the instantaneous
                frequency d(phi)/dt of every oscillator at the same times.
                This stores two arrays of shape (records, n).

        Returns:
            RunResult with the recorded times, r and psi.
            RunResult with the recorded times, r and psi, and, with
                record_phases=True, phases and inst_frequencies.
        """
        if steps < 0:
            raise ValueError(f"steps must not be negative, got {steps}")
        if record_every < 1:
            raise ValueError(f"record_every must be at least 1, got {record_every}")

        times, rs, psis, phases, inst = [], [], [], [], []
        for i in range(steps + 1):
            if i % record_every == 0 or i == steps:
                r, psi = order_parameter(self.phases)
                times.append(self.time)
                rs.append(r)
                psis.append(psi)
                if record_phases:
                    phases.append(self.phases.copy())
                    inst.append(derivative(self.phases,
                                           self.frequencies,
                                           self.coupling))
            if i < steps:
                self.step(dt)

        return RunResult(
                coupling=self.coupling,
                dt=dt,
                time=np.array(times),
                r=np.array(rs),
                psi=np.array(psis),
                phases=np.array(phases, dtype=float) if record_phases else None,
                inst_frequencies=np.array(inst, dtype=float) if record_phases else None)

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
        phases: phase of every oscillator, shape (records, n),
            not wrapped to [-pi, pi). None unless run(record_phases=True).
        inst_frequencies: instantaneous frequency d(phi)/dt of every
            oscillator, shape (records, n). None unless
            run(record_phases=True).
    """
    coupling: float | NDArray[np.float64]
    dt: float
    time: NDArray[np.float64]
    r: NDArray[np.float64]
    psi: NDArray[np.float64]
    phases: NDArray[np.float64] | None = None
    inst_frequencies: NDArray[np.float64] | None = None

    def save(self, path: str) -> None:
        """
        Saves all recorded arrays to a compressed NumPy file (.npz).
        Read it back with RunResult.load(path) or numpy.load(path).
        """
        arrays = {"coupling": np.asarray(self.coupling, dtype=float),
                  "dt": np.asarray(self.dt, dtype=float),
                  "time": self.time,
                  "r": self.r,
                  "psi": self.psi}
        if self.phases is not None:
            arrays["phases"] = self.phases
            arrays["inst_frequencies"] = self.inst_frequencies
        np.savez_compressed(path, **arrays)

    @classmethod
    def load(cls, path: str) -> RunResult:
        """
        Reads a file written by save().
        """
        with np.load(path) as data:
            coupling = data["coupling"]
            return cls(coupling=float(coupling)
                        if coupling.ndim == 0 else coupling,
                       dt=float(data["dt"]),
                       time=data["time"],
                       r=data["r"],
                       psi=data["psi"],
                       phases=data["phases"] if "phases" in data else None,
                       inst_frequencies=(data["inst_frequencies"]
                                         if "inst_frequencies" in data else None))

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
