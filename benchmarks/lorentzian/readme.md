# Reproducing the Kuramoto transition (Lorentzian frequencies)

`reproduce_lorentzian.py` runs the model at fixed N and steps the coupling K
from the incoherent state (r ≈ 0) to the synchronized state (r → 1), and
compares the results with two exact results for Lorentzian frequencies with
half-width γ:

- **Stationary state** (Kuramoto 1975, 1984):
$$
r =
\begin{cases}
\sqrt{1 - K_c/K} & K > K_c=2\gamma, \\
0 & K < K_c
\end{cases}
$$

- **Time evolution** (Ott & Antonsen 2008):
  $$
  \frac{dr}{dt} = -\gamma r + \frac{K}{2}(r - r^{3}).
  $$

![Kuramoto transition](outcomes/N_5000/reproduce_lorentzian.png)

This is the results of a system containing 5000 oscillators,
**(a)** Time-averaged $\langle r \rangle$ against K.
**(b)** $r(t)$ for $K = 0.5$, $1.5$ and $3 K_c$.

![Kuramoto transition](outcomes/N_500/reproduce_lorentzian.png)

The same system with a different number of oscillators $N=500$,
the finit-size effect influence.

## Run

```bash
python examples/reproduce_lorentzian.py            # N = 500, about 15 s
python examples/reproduce_lorentzian.py --n 5000   # closer to the theory
```

Options: `--n`, `--gamma`, `--k-max`, `--k-step`, `--transient`, `--steps`,
`--dt`, `--seed`, `--r0`, `--output`. The script writes a CSV and a PNG.

## Notes

- The frequencies are Lorentzian quantiles rather than random draws, which
  reduces the scatter at finite $N$.
- The model normalizes the coupling by $N − 1$ and the theory by $N$, so the
  script passes $K \cdot (N − 1)/N$.
- The Ott–Antonsen equation holds only on its invariant manifold. Panel (b)
  therefore starts from phases with a wrapped Cauchy distribution, with
  r(0) = `--r0`.
- Below $K_c$, $\langle r \rangle$ stays at about $1/\sqrt{N}$ rather than
$0$. This is a finite-size effect.

## References

- Y. Kuramoto, "Self-entrainment of a population of coupled non-linear
  oscillators", in *International Symposium on Mathematical Problems in
  Theoretical Physics*, Lecture Notes in Physics **39**, 420 (1975).
  doi:10.1007/BFb0013365
- Y. Kuramoto, *Chemical Oscillations, Waves, and Turbulence* (Springer,
  1984). doi:10.1007/978-3-642-69689-3
- E. Ott and T. M. Antonsen, "Low dimensional behavior of large systems of
  globally coupled oscillators", *Chaos* **18**, 037113 (2008).
  doi:10.1063/1.2930766
