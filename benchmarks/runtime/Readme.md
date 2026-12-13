### Benchmark: runtime against the number of oscillators

`benchmarks/benchmark_runtime.py` shows how the cost of a simulation grows
with the number of oscillators *N*, while the physics stays the same.

Only $N$ changes. Coupling strength, time step, number of steps and seed are
fixed. For each $N$ the script measures

1. **the runtime per Runge-Kutta step** for two versions of
    the right-hand side:
   * `derivative()`: the mean-field form, cost $\propto N$,
   * `_derivative_reference()`: the direct double sum, cost $\propto N^2$ ,
   used as a reference.

   Both start from the same state, and the script checks that they give the
   same order parameter.
2. **the stationary order parameter** $\langle r \rangle$,
    averaged over the second half of
   a longer run (fast version only).

### Why the fast version scales with N

The coupling sum can be rewritten with the order parameter
$re^{i\psi} = \Big\langle\sum_{j} e^{i\phi_{j}}\Big\rangle_N$
(Kuramoto 1975, 1984; see also Strogatz 2000; Acebrón et al. 2005):

$$\sum_{j} \sin(\varphi_j - \varphi_i) =
\cos\varphi_i \sum_j \sin\varphi_j - \sin\varphi_i \sum_j \cos\varphi_j =
N r \sin(\psi - \varphi_i)$$

The two sums are the same for every oscillator, so they are computed once
per evaluation: $\mathcal{O}(N)$ operations instead of $\mathcal{O}(N^2)$.

![runtime](./benchmark_runtime.png)

### Running it

```bash
python examples/benchmark_runtime.py
python examples/benchmark_runtime.py --sizes 1000 10000 100000 --coupling 3.0
python examples/benchmark_runtime.py --help
```

| Option | Default | Meaning |
|---|---|---|
| `--sizes` | 100 … 100000 | values of *N* |
| `--timing-steps` | 50 | steps used to measure the runtime |
| `--physics-steps` | 3000 | steps of the long run for ⟨*r*⟩ |
| `--coupling` | 2.5 | coupling strength *K* |
| `--dt` | 0.01 | time step |
| `--seed` | 1 | seed of the initial values |
| `--repeats` | 3 | repetitions; the fastest one is kept |
| `--max-reference-n` | 3000 | largest *N* for the slow reference |
| `--output` | `benchmark_runtime` | name of the `.csv` and `.png` files |

The script prints a table and writes `benchmark_runtime.csv` and
`benchmark_runtime.png`. With the defaults it takes about 1.5 minutes,
most of it for the reference at *N* = 2000.

## Example result

![Runtime per step and stationary order parameter against N](../imgs/benchmark_runtime.png)

*K* = 2.5, *dt* = 0.01, Gaussian frequencies (σ = 1); one CPU core,
NumPy 2.5. Absolute times depend on the computer; the slopes do not.

* The fast version grows like *N*<sup>1.05</sup>, the reference like
  *N*<sup>2.11</sup>, close to the expected exponents 1 and 2.
  For small *N* the fast version is dominated by fixed Python overhead,
  so its curve is flatter there.
* At *N* = 2000 the fast version is about 1600 times faster; *N* = 100 000
  takes about 10 ms per step.
* Both versions give the same *r* (difference below 10⁻¹⁷).
* ⟨*r*⟩ ≈ 0.87 for every *N*: above the critical coupling
  *K<sub>c</sub>* = σ√(8/π) ≈ 1.60 (Kuramoto 1984) the system synchronizes
  to the same degree, whatever its size. Small *N* fluctuate more
  (finite-size effects; Kuramoto and Nishikawa 1987).

## References

* Y. Kuramoto, "Self-entrainment of a population of coupled non-linear
  oscillators", in H. Araki (ed.), *International Symposium on Mathematical
  Problems in Theoretical Physics*, Lecture Notes in Physics **39**, 420–422,
  Springer (1975). [doi:10.1007/BFb0013365](https://doi.org/10.1007/BFb0013365)
* Y. Kuramoto, *Chemical Oscillations, Waves, and Turbulence*, Springer
  Series in Synergetics **19**, Springer (1984).
  [doi:10.1007/978-3-642-69689-3](https://doi.org/10.1007/978-3-642-69689-3)
* Y. Kuramoto and I. Nishikawa, "Statistical macrodynamics of large dynamical
  systems. Case of a phase transition in oscillator communities",
  *J. Stat. Phys.* **49**, 569–605 (1987).
  [doi:10.1007/BF01009349](https://doi.org/10.1007/BF01009349)
* S. H. Strogatz, "From Kuramoto to Crawford: exploring the onset of
  synchronization in populations of coupled oscillators", *Physica D*
  **143**, 1–20 (2000).
  [doi:10.1016/S0167-2789(00)00094-4](https://doi.org/10.1016/S0167-2789(00)00094-4)
* J. A. Acebrón, L. L. Bonilla, C. J. Pérez Vicente, F. Ritort and
  R. Spigler, "The Kuramoto model: A simple paradigm for synchronization
  phenomena", *Rev. Mod. Phys.* **77**, 137–185 (2005).
  [doi:10.1103/RevModPhys.77.137](https://doi.org/10.1103/RevModPhys.77.137)