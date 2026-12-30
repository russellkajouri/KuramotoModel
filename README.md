<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)"
    srcset="docs/source/_static/logo/logo-lockup-dark.svg">
    <img src="docs/source/_static/logo/logo-lockup.svg"
    alt="Kuramoto Model" width="460">
  </picture>
</p>

<p align="center">
  <b>Coupled phase oscillators, from drifting to synchrony.</b><br>
  A small, tested Python package for the Kuramoto model.
</p>

<p align="center">
  <a href="https://russellkajouri.github.io/kuramoto_model/">
  <img src="https://img.shields.io/badge/docs-online-0E7C86"
  alt="Documentation"></a>
  <img src="https://img.shields.io/badge/python-3.10%2B-16202E"
  alt="Python 3.10+">
  <a href="LICENSE">
  <img src="https://img.shields.io/badge/license-GPL--3.0-E4572E"
  alt="License: GPL-3.0"></a>
</p>

---

The logo tells the story of the model: three oscillators start out of step
and, pulled together by their coupling, end up moving as one.

`kuramoto_model` simulates $N$ phase oscillators with natural frequencies
$\omega_i$, coupled through the sine of their phase differences:

$$\dot{\varphi}_i = \omega_i + \frac{1}{N-1}
\sum_{j \neq i} K_{ij} \sin(\varphi_j - \varphi_i)$$

Synchronization is measured by the order parameter
$r e^{i\psi} = \frac{1}{N}\sum_j e^{i\varphi_j}$: *r* ≈ 0 when the phases are
spread out, *r* = 1 when they are all equal.

📖 [**Documentation:**](https://russellkajouri.github.io/kuramoto_model/)
covers the theory, usage, benchmarks and the full API.

## Features

- **Two right-hand sides**: the direct all-to-all sum, O(*N*²), and
  Kuramoto's mean-field form, O(*N*).
- **Any coupling**: one strength *K* for all pairs, or an (*N*, *N*) matrix
  with *K*<sub>ij</sub> = the effect of *j* on *i*, so directed coupling
  (*K*<sub>ij</sub> ≠ *K*<sub>ji</sub>) works too.
- **Your own initial state**: natural frequencies and phases can be given;
  by default they are Gaussian and uniform in [−π, π).
- **4th-order Runge–Kutta** integration and the order parameter.
- **Checked against theory**: runtime scaling and the exact Lorentzian
  transition (Kuramoto; Ott & Antonsen).

<p align="center">
  <img src="benchmarks/lorentzian/outcomes/N_5000/reproduce_lorentzian.png" alt="Synchronization transition" width="760">
</p>
<p align="center"><sub>
  (a) Stationary order parameter against coupling, compared with
  r = √(1 − K<sub>c</sub>/K). (b) Relaxation of r(t), compared with the
  Ott–Antonsen equation. N = 5000, Lorentzian frequencies.
</sub></p>

## Installation

```bash
git clone https://github.com/russellkajouri/kuramoto_model.git
cd kuramoto_model
python3 -m venv .venv
source .venv/bin/activate
pip install -e .
```

## Quick start

```python
from kuramoto_model import Kuramoto

model = Kuramoto(n=1000, coupling=2.5, seed=1)
result = model.run(steps=5000, dt=0.01, record_every=10)

print(f"final r = {result.r[-1]:.3f}")
print(f"average r over the second half = {result.mean_r():.3f}")
```

### Directed coupling

```python
import numpy as np
from kuramoto_model import Kuramoto

n = 100
K = np.random.default_rng(2).uniform(0, 4, size=(n, n))  # K[i, j]: effect of j on i
model = Kuramoto(n=n, coupling=K, seed=1)
result = model.run(steps=5000, dt=0.01)
```

### Changing the coupling during a run

```python
model = Kuramoto(n=500, coupling=0.5, seed=1)
model.run(steps=3000, dt=0.01)    # incoherent
model.coupling = 3.0              # continue from the current state
result = model.run(steps=3000, dt=0.01)
```

## Benchmarks

| | |
|---|---|
| <img src="benchmarks/runtime/benchmark_runtime.png" width="380"> | **Runtime against *N*.** The mean-field form scales as O(*N*) and the direct sum as O(*N*²), while the order parameter stays the same. |

```bash
python benchmarks/runtime/benchmark_runtime.py
python benchmarks/lorentzian/lorentzian.py --n 5000
```

## Tests

```bash
pip install pytest
pytest -v
```

The tests check the physics, not only that the code runs: a hand-computed
right-hand side, uncoupled rotation φ(0) + ωt, 4th-order convergence of the
integrator, *r* = 1 and *r* = 0 limits, synchronization for strong coupling,
and that invalid input raises a `ValueError`.

## Project layout

```
.
├── LICENSE
├── Makefile
├── README.md
├── README2.md
├── benchmarks
│   ├── lorentzian
│   └── runtime
├── docs
│   ├── build
│   ├── kuramoto_model_logo.zip
│   ├── make.bat
│   ├── requirements.txt
│   └── source
├── license_header.txt
├── pyproject.toml
├── src
│   └── kuramoto_model
└── tests
    ├── test_analysis.py
    ├── test_class.py
    ├── test_model.py
    └── test_run.py
```

## Roadmap

- parallel version with mpi4py (the same script on one or many processes),
- coupling networks, plots and a tutorial notebook.

## Citing

If you use this package, please cite the original works:

- Y. Kuramoto, *Lecture Notes in Physics* **39**, 420 (1975).
  [doi:10.1007/BFb0013365](https://doi.org/10.1007/BFb0013365)
- Y. Kuramoto, *Chemical Oscillations, Waves, and Turbulence* (Springer, 1984).
  [doi:10.1007/978-3-642-69689-3](https://doi.org/10.1007/978-3-642-69689-3)
- E. Ott and T. M. Antonsen, *Chaos* **18**, 037113 (2008).
  [doi:10.1063/1.2930766](https://doi.org/10.1063/1.2930766)

## License

GPL-3.0-or-later, see [LICENSE](LICENSE). Author: Russell Kajouri.
