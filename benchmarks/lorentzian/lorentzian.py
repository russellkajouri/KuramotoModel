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
From uncoupled to synchronized: reproducing two exact results.
For Lorentzian intrinsic frequencies,

    g(w) = (gamma/pi) / (gamma^2 + w^2),

the Kuramoto model has closed-form solutions for N -> infinity:

(a) Kuramoto (1975, 1984): the stationary order parameter is
        r = 0                   for K <= K_c = 2 gamma,
        r = sqrt(1 - K_c / K)   for K >  K_c.

(b) Ott and Antonsen (2008): r(t) follows
        dr/dt = -gamma r + (K/2) (r - r^3),
    whose solution is
    u(t) = r(t)^2 = u0 e^{2at} / (1 + K u0 (e^{2at} - 1) / (2a)),
    with a = K/2 - gamma.

The script runs N oscillators for K = 0 ... K_max and compares (a) the
time-averaged r and (b) r(t) for three coupling strengths with these formulas.
Result (b) holds for initial states on the Ott-Antonsen manifold, so for panel
(b) the phases start from a wrapped Cauchy distribution with r(0) = r0.

The theory uses K/N in the coupling term while the model uses K/(N-1);
the model is therefore run with K (N-1)/N, so both describe the same system.

Usage:
    python reproduce_lorentzian.py
    python reproduce_lorentzian.py --n 2000 --gamma 0.5 --k-max 5
"""

import argparse

import numpy as np

from kuramoto_model import Kuramoto


def lorentzian_frequencies(n, gamma):
    """
    n frequencies at the quantiles of a Lorentzian:
    w_i = gamma tan(pi (i - 1/2) / n - pi/2).
    Evenly spaced quantiles represent g(w)
    much better than random samples for finite n.
    """
    i = np.arange(1, n + 1)
    return gamma * np.tan(np.pi * (i - 0.5) / n - np.pi / 2)

def ott_antonsen_phases(n, r0, seed):
    """
    Initial phases on the Ott-Antonsen manifold with order parameter r0:
    a wrapped Cauchy distribution with mean resultant length r0,
    independent of the frequencies. The phases are taken at evenly spaced
    quantiles and assigned in random order.
    """
    u = (np.arange(1, n + 1) - 0.5) / n
    phases = 2 * np.arctan((1 - r0) / (1 + r0) * np.tan(np.pi * (u - 0.5)))
    return np.random.default_rng(seed).permutation(phases)

def stationary_r(k, gamma):
    """Kuramoto's exact result for N -> infinity."""
    kc = 2 * gamma
    return np.where(k > kc, np.sqrt(
        np.clip(1 - kc / np.maximum(k, 1e-12), 0, None)), 0.0)

def ott_antonsen_r(t, k, gamma, r0):
    """
    Exact r(t) of Ott and Antonsen (2008) for a Lorentzian, starting from r0.
    """
    a = k / 2 - gamma
    u0 = r0**2
    if abs(a) < 1e-12:                            # at K = K_c: du/dt = -K u^2
        u = u0 / (1 + k * u0 * t)
    else:
        growth = np.exp(2 * a * t)
        u = u0 * growth / (1 + k * u0 * (growth - 1) / (2 * a))
    return np.sqrt(u)


def new_model(n, k, gamma, seed, r0=None):
    """
    Model with Lorentzian frequencies; K rescaled from K/N (theory) to K/(N-1)
    (model). With r0, the phases start on the Ott-Antonsen manifold;
    otherwise they are uniform.
    """
    phases = None if r0 is None else ott_antonsen_phases(n, r0, seed)
    return Kuramoto(n=n, coupling=k * (n - 1) / n,
                    frequencies=lorentzian_frequencies(n, gamma),
                    phases=phases,
                    seed=seed)

def main():
    parser = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    parser.add_argument("--n", type=int, default=500, help="number of oscillators (500)")
    parser.add_argument("--gamma", type=float, default=0.5, help="Lorentzian half-width (0.5, K_c = 1)")
    parser.add_argument("--k-max", type=float, default=4.0, help="largest coupling (4.0)")
    parser.add_argument("--k-step", type=float, default=0.2, help="coupling step (0.2)")
    parser.add_argument("--transient", type=int, default=4000, help="steps thrown away (4000)")
    parser.add_argument("--steps", type=int, default=2000, help="steps averaged (2000)")
    parser.add_argument("--dt", type=float, default=0.01, help="time step (0.01)")
    parser.add_argument("--seed", type=int, default=1, help="seed of the initial phases (1)")
    parser.add_argument("--r0", type=float, default=0.05, help="r(0) for panel (b) (0.05)")
    parser.add_argument("--output", default="reproduce_lorentzian", help="name of the .csv and .png")
    args = parser.parse_args()

    n, gamma, kc = args.n, args.gamma, 2.0 * args.gamma
    couplings = np.round(np.arange(0.0, args.k_max + 1e-9, args.k_step), 10)

    # (a) stationary order parameter against K
    print(notification:=f"""
        {'N:':<10s}{n:<10d}
        {'gamma:':<10s}{gamma:<10g}
        {'K_c:':<10s}{kc:<10g}
        {'k-max:':<10s}{args.k_max:<10g}
        {'k-step:':<10s}{args.k_step:<10g}
        {'transient:':<10s}{args.transient:<10g}
        {'steps:':<10s}{args.steps:<10g}
        {'dt:':<10s}{args.dt:<10g}
        {'seed:':<10s}{args.seed:<10g}
        {'r0:':<10s}{args.r0:<10g}
    """)
    print(notification, file=open('notification.txt', 'w'), flush=True)
    print(f"{'K':<10s} | {'<r>':<10s} | {'std':<10s} | {'theory':<10s} |")
    rows = []
    for k in couplings:
        result = new_model(n, k, gamma, args.seed).run(args.transient + args.steps, args.dt)
        stationary = result.r[result.time >= args.transient * args.dt]
        rows.append((k, stationary.mean(), stationary.std(), float(stationary_r(k, gamma))))
        print(f"{k:<10.2f} | {rows[-1][1]:<10.4f} | {rows[-1][2]:<10.4f} | "
              f"{rows[-1][3]:<10.4f} |", flush=True)
    rows = np.array(rows)
    np.savetxt(f"{args.output}.csv", rows, delimiter=",", comments="# ",
               header="K,r_mean,r_std,r_theory")
    print(f"wrote {args.output}.csv")

    # (b) r(t) for three couplings, compared with Ott-Antonsen
    trajectories = []
    for factor in (0.5, 1.5, 3.0):
        k = factor * kc
        result = new_model(n, k, gamma, args.seed, r0=args.r0).run(args.transient, args.dt,
                                                                    record_every=10)
        trajectories.append((k, result.time, result.r))

    plot(rows, trajectories, n, gamma, f"{args.output}.png")


def plot(rows, trajectories, n, gamma, filename):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib is not installed: no figure written")
        return

    kc = 2 * gamma
    fig, (ax_k, ax_t) = plt.subplots(1, 2, figsize=(7.5, 3.2))

    k_fine = np.linspace(0, rows[:, 0].max(), 400)
    ax_k.plot(k_fine, stationary_r(k_fine, gamma), "-", color="xkcd:black", lw=1,
              label=r"$\sqrt{1-K_c/K}$")
    ax_k.errorbar(rows[:, 0], rows[:, 1], yerr=rows[:, 2], fmt="o", ms=3, capsize=2, lw=0.6,
                  color="xkcd:tomato", label=f"simulation, $N={n}$")
    ax_k.axvline(kc, color="gray", ls="--", lw=0.6)
    ax_k.set(xlim=(0, rows[:, 0].max()), ylim=(0, 1.02), xlabel=r"$K$",
             ylabel=r"$\langle r \rangle$", title=rf"(a) $K_c = 2\gamma = {kc:g}$")
    ax_k.legend(fontsize=7, frameon=False, loc="lower right")

    colors = ("xkcd:dark cyan", "xkcd:tomato", "xkcd:purple")
    for (k, t, r), color in zip(trajectories, colors, strict=True):
        ax_t.plot(t, r, "-", lw=0.8, color=color, label=rf"$K = {k / kc:g}\,K_c$")
        ax_t.plot(t, ott_antonsen_r(t, k, gamma, r[0]), "--", lw=1, color="xkcd:black")
    ax_t.plot([], [], "--", color="xkcd:black", lw=1, label="Ott–Antonsen")
    ax_t.set(xlim=(0, trajectories[0][1].max()), ylim=(0, 1.02), xlabel=r"$t$", ylabel=r"$r(t)$",
             title="(b) relaxation to the stationary state")
    ax_t.legend(fontsize=7, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.12))

    for ax in (ax_k, ax_t):
        ax.tick_params(which="both", direction="in", top=True, right=True)
    fig.tight_layout()
    fig.savefig(filename, dpi=300)
    print(f"wrote {filename}")


if __name__ == "__main__":
    main()