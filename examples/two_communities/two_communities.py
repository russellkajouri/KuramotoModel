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
Coupling matrix example: two communities of oscillators.

Two groups have natural frequencies centred at +omega0 and -omega0.
Inside each group the coupling is strong, so every group synchronizes on
its own. The coupling between the groups decides whether the two clusters
also lock to each other:

* weak inter-group coupling: two clusters rotating at different speeds, so
  the global order parameter r beats between 0 and 1;
* strong inter-group coupling: the clusters lock and r stays high (near 1).

Since K[i, j] is the effect of j on i, the matrix has four blocks:

    K = | K_in    K_out |
        | K_out   K_in  |

Asymmetric coupling!

Usage:
    python examples/two_communities.py
    python examples/two_communities.py --k-out 0.3 4.0 --output two_communities
"""

import argparse

import matplotlib.pyplot as plt
import numpy as np

from kuramoto_model import Kuramoto, order_parameter


def block_coupling(n_group: int, k_in: float, k_out: float) -> np.ndarray:
    """
    Return the (2 n_group, 2 n_group) matrix of two coupled communities.
    """
    n = 2 * n_group
    coupling = np.full((n, n), k_out)
    coupling[:n_group, :n_group] = k_in
    coupling[n_group:, n_group:] = k_in
    return coupling


def simulate(coupling, frequencies, phases, steps, dt, record_every):
    """
    Integrate and record r of each group and of the whole population.
    """
    n_group = len(frequencies) // 2
    model = Kuramoto(len(frequencies), coupling, frequencies, phases, seed=1)
    time, r_a, r_b, r_all = [], [], [], []
    for step in range(steps + 1):
        if step % record_every == 0:
            time.append(model.time)
            r_a.append(order_parameter(model.phases[:n_group])[0])
            r_b.append(order_parameter(model.phases[n_group:])[0])
            r_all.append(order_parameter(model.phases)[0])
        if step < steps:
            model.step(dt)
    return np.array(time), np.array(r_a), np.array(r_b), np.array(r_all)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--n-group", type=int, default=200)
    parser.add_argument("--f-model", type=str, default='normal',
                        choices=['normal', 'cauchy'])
    parser.add_argument("--omega0", type=float, default=1.0)
    parser.add_argument("--sigma", type=float, default=0.2)
    parser.add_argument("--k-in", type=float, default=3.0)
    parser.add_argument("--k-out", type=float, nargs=2, default=[0.3, 4.0])
    parser.add_argument("--steps", type=int, default=6000)
    parser.add_argument("--dt", type=float, default=0.01)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output", default="two_communities")
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    n_group = args.n_group

    ## assiging random frequencies from a normal distribution.
    if args.f_model == 'normal':
        frequencies = np.concatenate([
            rng.normal(+args.omega0, args.sigma, n_group),
            rng.normal(-args.omega0, args.sigma, n_group),
        ])
    else:
        frequencies = np.concatenate([
            +rng.standard_cauchy(n_group),
            -rng.standard_cauchy(n_group),
        ])

    ## assiging phases from a uniform distribution
    phases = rng.uniform(-np.pi, np.pi, 2 * n_group)

    fig = plt.figure(figsize=(9, 3.2), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[0.8, 1, 1])

    ax = fig.add_subplot(grid[0])
    matrix = block_coupling(n_group, args.k_in, args.k_out[0])
    image = ax.imshow(matrix, cmap="Greys", vmin=0, vmax=max(args.k_in, *args.k_out))
    ax.set_title(r"(a) $K_{ij}$")
    ax.set_xlabel("j (influencing)")
    ax.set_ylabel("i (influenced)")
    ax.set_xticks([0, n_group, 2 * n_group - 1])
    ax.set_yticks([0, n_group, 2 * n_group - 1])
    ax.text(n_group / 2, n_group / 2, r"$K_\mathrm{in}$", ha="center", va="center", color="w")
    ax.text(1.5 * n_group, n_group / 2, r"$K_\mathrm{out}$", ha="center", va="center")
    fig.colorbar(image, ax=ax, shrink=0.8)

    for panel, k_out in zip("bc", args.k_out, strict=True):
        coupling = block_coupling(n_group, args.k_in, k_out)
        time, r_a, r_b, r_all = simulate(coupling, frequencies, phases,
                                         args.steps, args.dt, record_every=5)
        ax = fig.add_subplot(grid["bc".index(panel) + 1])
        ax.plot(time, r_a, color="xkcd:teal", lw=1, label="group A")
        ax.plot(time, r_b, color="xkcd:orange", lw=1, ls="--", label="group B")
        ax.plot(time, r_all, color="k", lw=1, label="all")
        ax.set_title(rf"({panel}) $K_\mathrm{{out}} = {k_out:g}$")
        ax.set_xlabel("$t$")
        ax.set_ylim(0, 1.05)
        if panel == "b":
            ax.set_ylabel("$r$")
        ax.tick_params(direction="in", top=True, right=True)
        print(f"K_out = {k_out:g}: <r_A> = {r_a[len(r_a) // 2:].mean():.3f}, "
              f"<r_B> = {r_b[len(r_b) // 2:].mean():.3f}, "
              f"<r> = {r_all[len(r_all) // 2:].mean():.3f}")
    ax.legend(frameon=False, fontsize=8, loc="lower right")

    fig.savefig(f"{args.output}.png", dpi=200)
    print(f"wrote {args.output}.png")


if __name__ == "__main__":
    main()