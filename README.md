# kuramoto_model

A small, tested Python package for the **Kuramoto model** of coupled phase
oscillators, integrated with the 4th-order Runge-Kutta method.

This is the **serial version (0.1.0)**: the whole model runs in one
process. A parallel version with mpi4py is planned on top of it.

## The model

Each oscillator *i* has a phase φ<sub>i</sub> and an intrinsic frequency
ω<sub>i</sub>. With all-to-all coupling of strength *K*:

$$\dot{\varphi}_i = \omega_i + \frac{K}{N-1} \sum_{j=1}^{N} \sin(\varphi_j - \varphi_i)$$

The term *j* = *i* is zero, so every oscillator feels the *N* − 1 others.

Synchronization is measured with the order parameter

$$r\, e^{i\psi} = \frac{1}{N} \sum_{j=1}^{N} e^{i\varphi_j}$$

*r* ≈ 0 means the phases are spread out (incoherent), *r* = 1 means all
phases are equal. For Gaussian frequencies with standard deviation σ,
synchronization sets in at the critical coupling
K<sub>c</sub> = σ √(8/π) ≈ 1.596 σ.

### Time integration

All phases form one vector φ, and *f*(φ) is the right-hand side above.
One Runge-Kutta step of size *h*:

$$
\begin{aligned}
k_1 &= f(\varphi_n), & k_2 &= f(\varphi_n + \tfrac{h}{2} k_1), \\
k_3 &= f(\varphi_n + \tfrac{h}{2} k_2), & k_4 &= f(\varphi_n + h k_3), \\
\varphi_{n+1} &= \varphi_n + \tfrac{h}{6} (k_1 + 2k_2 + 2k_3 + k_4)
\end{aligned}
$$

All oscillators move to each intermediate stage together, because the
coupling of oscillator *i* depends on the intermediate phases of all the
others.

## Installation

```bash
git clone https://github.com/russellkajouri/kuramoto_model.git
cd kuramoto_model
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[test]"
```

`-e` installs the package in editable mode: changes in `src/` take effect
without reinstalling.

## Quick start

```python
from kuramoto_model import Kuramoto

model = Kuramoto(n=1000, coupling=2.5, seed=1)
result = model.run(steps=5000, dt=0.01, record_every=10)

print(f"final r = {result.r[-1]:.3f}")
print(f"average r over the second half = {result.mean_r():.3f}")
```

## What the package contains

| Name | Module | Purpose |
|---|---|---|
| `derivative(phases, frequencies, coupling)` | `model` | right-hand side dφ/dt of all oscillators |
| `rk4_step(phases, frequencies, coupling, dt)` | `model` | one Runge-Kutta step, returns the new phases |
| `Kuramoto(n, coupling, frequencies, phases, seed)` | `model` | holds the state; `step(dt)` and `run(...)` |
| `RunResult` | `model` | result of `run()`: `time`, `r`, `psi`, `mean_r()` |
| `order_parameter(phases)` | `analysis` | returns `(r, psi)`; also works for a time series |

### `Kuramoto`

```python
model = Kuramoto(
    n=500,               # number of oscillators (>= 2)
    coupling=1.5,        # coupling strength K (>= 0)
    frequencies=None,    # default: standard Gaussian
    phases=None,         # default: uniform in [-pi, pi)
    seed=1,              # None = different values every time
)

model.step(dt=0.01)                      # one RK4 step
result = model.run(steps=2000, dt=0.01)  # many steps, records r
model.coupling = 3.0                     # change K and continue from the current state
model.phases, model.frequencies, model.time
```

Invalid input (fewer than 2 oscillators, negative coupling, wrong number
of phases or frequencies, NaN values, `dt <= 0`) raises a `ValueError`.

### Using the functions directly

The functions can also be used without the class, for example to try
another integrator:

```python
import numpy as np
from kuramoto_model import derivative, rk4_step, order_parameter

phases = np.random.default_rng(1).uniform(-np.pi, np.pi, 100)
frequencies = np.zeros(100)

for _ in range(1000):
    phases = rk4_step(phases, frequencies, coupling=1.0, dt=0.01)

r, psi = order_parameter(phases)
```

## Project layout

```
kuramoto_model/
├── pyproject.toml          # package metadata and dependencies
├── README.md
├── LICENSE
├── src/kuramoto_model/
│   ├── __init__.py         # what `import kuramoto_model` provides
│   ├── model.py            # derivative, rk4_step, Kuramoto, RunResult
│   └── analysis.py         # order_parameter
└── tests/
    ├── test_model.py
    └── test_analysis.py
```

## Tests

```bash
pytest -v
```

The tests check the physics, not only that the code runs:

* the right-hand side against a case computed by hand,
* uncoupled oscillators rotate exactly as φ(0) + ωt,
* the Runge-Kutta method is 4th order: halving `dt` reduces the error
  about 16 times,
* *r* = 1 for equal phases and *r* = 0 for evenly spread phases,
* strong coupling synchronizes the oscillators and weak coupling does not,
* invalid input raises a `ValueError`.

## Planned

* faster O(*N*) right-hand side for all-to-all coupling,
* parallel version with mpi4py (the same script on one or many processes),
* coupling networks, plots and a tutorial notebook.

## License

GPL-3.0-or-later, see [LICENSE](LICENSE). Author: Russell Kajouri.
