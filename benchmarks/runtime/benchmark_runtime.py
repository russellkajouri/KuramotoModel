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

"""
Runtime against the number of oscillators N.

Everything except N stays fixed: coupling strength, time step, number of
steps and seed. For each N the script measures

1. the runtime per RK4 step, for two versions of the right-hand side:
   * fast:      derivative(),            cost grows like N   (mean-field form)
   * reference: _derivative_reference(), cost grows like N^2 (direct double sum)
   Both start from the same state; the script checks that they give the same
   order parameter, so only the runtime differs.

2. the stationary order parameter <r> from a longer run (fast version only).
   Above the critical coupling it is about the same for every N: the physics
   does not depend on N, only the cost does.

Usage:
    python benchmark_runtime.py
    python benchmark_runtime.py --sizes 1000 10000 100000 --coupling 3.0
    python benchmark_runtime.py --help

Output: a table on screen, benchmark_runtime.csv and benchmark_runtime.png.
"""

import argparse
import time

import numpy as np

from kuramoto_model import Kuramoto, order_parameter
from kuramoto_model.model import _derivative_reference


def run_reference(model, steps, dt):
    """
    The same RK4 integration as Kuramoto.run(), but with the O(N^2)
    reference right-hand side. Returns the final phases.
    """
    phases, omega, k = model.phases.copy(), model.frequencies, model.coupling
    for _ in range(steps):
        k1 = _derivative_reference(phases, omega, k)
        k2 = _derivative_reference(phases + 0.5 * dt * k1, omega, k)
        k3 = _derivative_reference(phases + 0.5 * dt * k2, omega, k)
        k4 = _derivative_reference(phases + dt * k3, omega, k)
        phases = phases + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
    return phases


def best_time(function, repeats):
    """
    Shortest wall time of up to 'repeats' runs (the least disturbed one).
    Runs longer than 1 s are not repeated, to keep the benchmark short.
    """
    best, result = np.inf, None
    for _ in range(repeats):
        start = time.perf_counter()
        result = function()
        elapsed = time.perf_counter() - start
        best = min(best, elapsed)
        if elapsed > 1.0:
            break
    return best, result


def benchmark(sizes,
              timing_steps,
              physics_steps,
              dt, coupling,
              seed, repeats,
              max_reference_n):
    rows = []
    for n in sizes:
        # a fresh model for every run, so all
        # runs of one N start from the same state
        def new_model(n=n):
            return Kuramoto(n=n, coupling=coupling, seed=seed)

        # 1. runtime per step, and a check that both versions agree
        t_fast, result = best_time(
            lambda: new_model().run(steps=timing_steps,
                                    dt=dt,
                                    record_every=timing_steps),
                                    repeats)

        t_ref, r_diff = np.nan, np.nan
        if n <= max_reference_n:
            t_ref, phases_ref = best_time(
                lambda: run_reference(new_model(),
                                      timing_steps,
                                      dt),
                                      repeats)

            r_diff = abs(order_parameter(phases_ref)[0] - result.r[-1])
        ## averaging
        t_fast, t_ref = t_fast / timing_steps, t_ref / timing_steps

        # 2. stationary order parameter: average over
        # the second half of a long run
        long_run = new_model().run(steps=physics_steps,
                                   dt=dt,
                                   record_every=10)

        r_mean = long_run.mean_r()
        r_std = float(np.std(long_run.r[len(long_run.r) // 2:]))
        rows.append((n, t_fast, t_ref, r_mean, r_std, r_diff))
        print(f"{n:<15d} | {t_fast * 1e3:<15g} | {t_ref * 1e3:<15g} | "
              f"{t_ref / t_fast:<15g} | "
              f"{r_mean:<7.5f} +- {r_std:<7.5f} | {r_diff:<15e}|", flush=True)
    return np.array(rows)


def slope(sizes, times):
    """
    Exponent a in time ~ N^a, fitted on the larger half of the sizes.
    """
    ok = np.isfinite(times)
    sizes, times = sizes[ok], times[ok]
    if sizes.size < 2:
        return np.nan
    half = sizes.size // 2
    return np.polyfit(np.log(sizes[half:]), np.log(times[half:]), 1)[0]


def plot(rows, dt, coupling, physics_steps, filename):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: no figure written")
        return

    n, t_fast, t_ref, r_mean, r_std, _ = rows.T
    fig, (ax_time, ax_r) = plt.subplots(1, 2, figsize=(6, 3))

    ok = np.isfinite(t_ref)
    fast_alpha=slope(n, t_fast)
    ref_alpha=slope(n, t_ref)
    ax_time.plot(n, t_fast * 1e3, "o-", ms=3, lw=0,
                   color="xkcd:tomato",
                   label=r"$\mathrm{Fast, \alpha=}$"+f"{fast_alpha:.2f}")
    ax_time.plot(n[ok], t_ref[ok] * 1e3, "s-", ms=3, lw=0,
                   color="xkcd:dark cyan",
                   label=r"$\mathrm{Ref, \alpha=}$"+f"{ref_alpha:.2f}")

    # guide lines through the last point of each curve
    ax_time.plot(n, t_fast[-1] * 1e3 * n / n[-1], ":",
                   color="xkcd:black", lw=0.5, label=r"$\propto N$")
    if ok.any():
        last = np.flatnonzero(ok)[-1]
        ax_time.plot(n[ok], t_ref[last] * 1e3 * (n[ok] / n[last]) ** 2,
                       "--", color="xkcd:black",
                       lw=0.5, label=r"$\propto N^2$")

    ax_time.tick_params(which='both', direction='in', top=True, right=True)
    ax_time.set(xlim=(9e1,1e6,),
                ylim=(1e-2,1e2),
                xscale='log',
                yscale='log',
                xlabel=r"$N$",
                ylabel=r"$\mathrm{time\, [ms]}$",
                title=r"$\mathrm{time \propto N^{\alpha}}$",)
    ax_time.legend(fontsize=5, frameon=False, ncols=2)


    ax_r.errorbar(n, r_mean, yerr=r_std,
                  ms=3, color='xkcd:tomato',
                  fmt="o--",
                  capsize=3,
                  capthick=0.5,
                  lw=0.5,)

    ax_r.tick_params(which='both', direction='in', top=True, right=True)
    ax_r.set(xlim=(9e1, 1e6),
             ylim=(0, 1.02),
             xscale="log",
             xlabel=r"$N$",
             ylabel=r"$\langle r \rangle$",
             title=fr"$t={physics_steps * dt:g}\,\tau$")
    fig.tight_layout()
    fig.savefig(filename, dpi=300)
    print(f"wrote {filename}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sizes", type=int, nargs="+",
                        default=[100, 200, 400, 500, 1000, 2000, 4000, 5000,
                                 10_000, 20_000, 40_000, 50_000,
                                 100_000, 200_000])
    parser.add_argument("--timing-steps", type=int, default=1000,
                        help="RK4 steps used to measure the runtime (1000)")
    parser.add_argument("--physics-steps", type=int, default=5000,
                        help="RK4 steps of the long run for <r> (5000)")
    parser.add_argument("--dt", type=float, default=0.01,
                        help="time step (0.01)")
    parser.add_argument("--coupling", type=float, default=2.5,
                        help="coupling strength K (2.5)")
    parser.add_argument("--seed", type=int, default=42,
                        help="seed of the initial values (42)")
    parser.add_argument("--repeats", type=int, default=3,
                        help="repetitions, best time kept (default 3)")
    parser.add_argument("--max-reference-n", type=int, default=1000,
                        help="largest N for the slow reference (1000)")
    parser.add_argument("--output", default="benchmark_runtime",
                        help="name of the .csv and .png files")
    args = parser.parse_args()

    sizes = sorted(set(args.sizes))
    print(f"""
    {'coupling K':<15s}:{args.coupling:<15g}
    {'timestep dt':<15s}:{args.dt:<15g}
    {'RNG seed':<15s}:{args.seed:<15g}
    ---------------
    {'runtime from:':<15s}{args.timing_steps:<15g} steps
    {'<r> from:':<15s}{args.physics_steps:<15g} steps
    ---------------
    """)
    print(f"{'N-oscillator':<15s} | {'fast ms/step':<15s} | "
          f"{'ref ms/step':<15s} | {'speed-up':<15s} | {'<r>':<18s} | "
          f"{'abs(r_ref-r)':<15s}|")
    rows = benchmark(sizes,
                     args.timing_steps,
                     args.physics_steps,
                     args.dt,
                     args.coupling,
                     args.seed,
                     args.repeats,
                     args.max_reference_n)

    np.savetxt(f"{args.output}.csv", rows, delimiter=",",
               header="N,seconds_per_step_fast,seconds_per_step_reference," + \
               "r_mean,r_std,abs_r_difference", comments="# ")
    print(f"wrote {args.output}.csv")
    print(f"fitted exponent (time ~ N^a): fast "
          f"a = {slope(rows[:, 0], rows[:, 1]):.2f}, "
          f"reference a = {slope(rows[:, 0], rows[:, 2]):.2f}")
    plot(rows, args.dt, args.coupling,
         args.physics_steps, f"{args.output}.png")


if __name__ == "__main__":
    main()