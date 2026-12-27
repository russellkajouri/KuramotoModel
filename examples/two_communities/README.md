# Two communities: a coupling-matrix example

`two_communities.py` shows what a coupling **matrix** adds to the Kuramoto
model. The population is split into two groups ("communities") with
different natural frequencies. The oscillators are strongly coupled inside
each group and more weakly between the groups. Depending on the coupling
between the groups, the system ends up in one of two states:

* **Two separate clusters.** Each group synchronizes on its own, but the
  two clusters rotate at different speeds, so the global order parameter
  beats between 0 and 1.
* **One locked state.** The two clusters lock to each other, with a
  constant phase lag, and the global order parameter stays high.

![Two communities](two_communities.png)

**(a)** The coupling matrix *K*<sub>ij</sub>, with *i* the influenced and
*j* the influencing oscillator. **(b)** Weak coupling between the groups:
each group is synchronized (*r*<sub>A</sub>, *r*<sub>B</sub> ≈ 1), but the
global *r* beats. **(c)** Strong coupling between the groups: the clusters
lock and the global *r* stays at about 0.96.

Two populations of interacting Kuramoto oscillators were first studied by
Okuda and Kuramoto [1]. The case of different natural frequencies and
arbitrary coupling between populations was developed in [2, 3]. In complex
networks, the same mechanism, fast synchronization inside communities and
slower synchronization between them, reveals the community structure of the
network [4, 5].

---

## 1. Model

This package integrates

$$
\frac{d\varphi_i}{dt} = \omega_i + \frac{1}{N-1}
\sum_{j \neq i} K_{ij} \sin(\varphi_j - \varphi_i),
\qquad i = 1, \dots, N,
$$

where *K*<sub>ij</sub> is the effect of oscillator *j* on oscillator *i*
[6, 7]. Here the *N* = 2*n* oscillators form two groups, A (the first *n*)
and B (the last *n*), with a block coupling matrix

$$
K = \begin{pmatrix} K_\mathrm{in}\,\mathbf{1} & K_\mathrm{out}\,\mathbf{1} \\ K_\mathrm{out}\,\mathbf{1} & K_\mathrm{in}\,\mathbf{1} \end{pmatrix},
$$

where **1** is the *n* × *n* matrix of ones; the diagonal is ignored. In
code:

```python
coupling = np.full((2 * n, 2 * n), k_out)
coupling[:n, :n] = k_in
coupling[n:, n:] = k_in
```

The natural frequencies are Gaussian, centred at +ω<sub>0</sub> in group A
and −ω<sub>0</sub> in group B, with standard deviation σ.

## 2. Group order parameters

Each group has its own order parameter,

$$
r_A e^{i\psi_A} = \frac{1}{n} \sum_{j \in A} e^{i\varphi_j},
\qquad
r_B e^{i\psi_B} = \frac{1}{n} \sum_{j \in B} e^{i\varphi_j},
$$

and the global one is their average, $r e^{i\psi} = \tfrac12 (r_A e^{i\psi_A} + r_B e^{i\psi_B})$.

With these, the equation of an oscillator in group A becomes a mean-field
equation with two fields, one from each group [2, 3]:

$$
\frac{d\varphi_i}{dt} = \omega_i
+ \kappa_\mathrm{in}\, r_A \sin(\psi_A - \varphi_i)
+ \kappa_\mathrm{out}\, r_B \sin(\psi_B - \varphi_i),
\qquad
\kappa = \frac{n}{N-1}\, K \approx \frac{K}{2}.
$$

The same holds for group B with A and B exchanged. The factor *n*/(*N* − 1)
comes from this package's 1/(*N* − 1) normalization: each group contains only
half of the oscillators.

## 3. Synchronization inside each group

If the groups were uncoupled (*K*<sub>out</sub> = 0), each would be a
classical Kuramoto model with coupling κ<sub>in</sub>. For a Gaussian
frequency distribution it synchronizes above [6, 8]

$$
\kappa_{\mathrm{in},c} = \frac{2}{\pi g(0)} = \sqrt{\frac{8}{\pi}}\,\sigma
\quad\Longrightarrow\quad
K_{\mathrm{in},c} = \sqrt{\frac{8}{\pi}}\,\sigma\,\frac{N-1}{n}.
$$

With the defaults (σ = 0.2, *n* = 200), *K*<sub>in,c</sub> ≈ 0.64.
*K*<sub>in</sub> = 3 is far above that, so both groups are almost fully
synchronized, *r*<sub>A</sub> ≈ *r*<sub>B</sub> ≈ 0.99.

## 4. Locking between the groups

Once each group is synchronized, it behaves like **one big oscillator** with
phase ψ<sub>A</sub> or ψ<sub>B</sub> [1, 2]. With *r*<sub>A</sub> ≈
*r*<sub>B</sub> ≈ 1, the mean phases follow

$$
\dot\psi_A \approx \Omega_A + \kappa_\mathrm{out} \sin(\psi_B - \psi_A),
\qquad
\dot\psi_B \approx \Omega_B + \kappa_\mathrm{out} \sin(\psi_A - \psi_B),
$$

where Ω<sub>A</sub> ≈ +ω<sub>0</sub> and Ω<sub>B</sub> ≈ −ω<sub>0</sub> are
the mean natural frequencies of the groups. The phase difference
θ = ψ<sub>A</sub> − ψ<sub>B</sub> then obeys the **Adler equation** [9]:

$$
\dot\theta = \Delta\omega - 2\kappa_\mathrm{out} \sin\theta,
\qquad
\Delta\omega = \Omega_A - \Omega_B = 2\omega_0.
$$

This equation has two regimes.

**Locked, 2κ<sub>out</sub> ≥ Δω.** θ settles at a fixed point, the
phase lag

$$
\sin\theta^\ast = \frac{\Delta\omega}{2\kappa_\mathrm{out}},
$$

and both clusters rotate together at the mean frequency
(Ω<sub>A</sub> + Ω<sub>B</sub>)/2. Since the two clusters stay θ* apart, the
global order parameter is

$$
r = r_g \cos\frac{\theta^\ast}{2},
$$

where *r*<sub>g</sub> ≈ *r*<sub>A</sub> ≈ *r*<sub>B</sub>. It is close to,
but below, 1. The threshold in terms of the matrix entry is

$$
K_{\mathrm{out},c} = \frac{\Delta\omega}{2}\,\frac{N-1}{n} \approx \Delta\omega .
$$

**Drifting, 2κ<sub>out</sub> < Δω.** θ keeps increasing, non-uniformly. The
two clusters pass each other periodically with the beat period

$$
T = \frac{2\pi}{\sqrt{\Delta\omega^2 - (2\kappa_\mathrm{out})^2}},
$$

and the global order parameter oscillates as
$r(t) = r_g\,|\cos(\theta(t)/2)|$, from about 1 (clusters aligned) to about 0
(clusters opposite). The coupling also slows the beat: *T* is longer than
the bare period 2π/Δω.

### Directed coupling

If the coupling is not symmetric, with *K*<sub>AB</sub> (B acting on A) ≠
*K*<sub>BA</sub> (A acting on B), the same steps give

$$
\dot\theta = \Delta\omega - (\kappa_{AB} + \kappa_{BA}) \sin\theta,
$$

so the clusters lock when κ<sub>AB</sub> + κ<sub>BA</sub> ≥ Δω. Only the
total coupling matters for locking. The asymmetry decides the common
frequency, which moves towards that of the group with the weaker incoming
coupling (the "leader"). The rich behaviour of asymmetric populations beyond
this simple picture is discussed in [2].

## 5. Simulation against theory

Defaults: *n* = 200 per group, ω<sub>0</sub> = 1, σ = 0.2,
*K*<sub>in</sub> = 3, Δ*t* = 0.01, 6000 steps, seed 1.

| | *K*<sub>out</sub> = 0.3 (drifting) | *K*<sub>out</sub> = 4 (locked) |
|---|---|---|
| κ<sub>out</sub> = *K*<sub>out</sub> *n*/(*N* − 1) | 0.150 | 2.005 |
| regime from §4 (threshold *K*<sub>out,c</sub> ≈ 2.0) | 2κ<sub>out</sub> < Δω | 2κ<sub>out</sub> > Δω |
| ⟨*r*<sub>A</sub>⟩, ⟨*r*<sub>B</sub>⟩ | 0.992, 0.993 | 0.998, 0.998 |
| beat period *T*: simulation / theory | 3.17 / 3.18 | — |
| phase lag θ* (theory) | — | 29.9° |
| global ⟨*r*⟩: simulation / theory | 0.63 (time average) | 0.964 / 0.965 |

The reduced two-cluster model predicts both the beat period and the locked
value of *r* to better than 1 %.

## 6. Running the example

```bash
python examples/two_communities.py
```

It takes about 5 s and writes `two_communities.png`, printing the
time-averaged order parameters for each value of *K*<sub>out</sub>:

```
K_out = 0.3: <r_A> = 0.992, <r_B> = 0.993, <r> = 0.645
K_out = 4: <r_A> = 0.998, <r_B> = 0.998, <r> = 0.964
wrote two_communities.png
```

| Option | Default | Meaning |
|---|---|---|
| `--n-group` | 200 | oscillators per group (*N* = 2 × n-group) |
| `--omega0` | 1.0 | mean natural frequencies ±ω<sub>0</sub> |
| `--sigma` | 0.2 | spread of the frequencies inside a group |
| `--k-in` | 3.0 | coupling inside each group |
| `--k-out` | 0.3 4.0 | the two inter-group couplings, panels (b) and (c) |
| `--steps`, `--dt` | 6000, 0.01 | integration length and time step |
| `--seed` | 1 | seed for frequencies and initial phases |
| `--output` | `two_communities` | name of the output figure |

Things to try:

* `--k-out 1.8 2.2` puts the two values just below and above the locking
  threshold; close to it, the beat period grows without bound.
* `--k-in 0.4` puts the coupling inside the groups below *K*<sub>in,c</sub>.
  In panel (b) the groups no longer synchronize (*r*<sub>A</sub>,
  *r*<sub>B</sub> ≈ 0.1) and the two-cluster picture fails. In panel (c) the
  strong coupling between the groups synchronizes everything anyway.
* `--omega0 0` gives one population with two identical groups: they lock
  for any *K*<sub>out</sub> > 0.

## 7. Notes

* The script calls `model.step()` in a loop rather than `model.run()`,
  because `run()` records only the global order parameter, not each
  group's.
* `block_coupling()` builds the matrix and is easy to extend to more groups,
  or to a directed matrix with different upper and lower blocks.
* The two-cluster theory of §4 assumes *r*<sub>A</sub> ≈ *r*<sub>B</sub> ≈ 1.
  For partially synchronized groups, the locking threshold also depends on
  *r*<sub>A</sub>, *r*<sub>B</sub> and the frequency spread; for Lorentzian
  frequencies this can be treated exactly with the Ott–Antonsen reduction
  [3, 10].
* Both groups start from the same random phases and frequencies for the two
  panels, so the difference between (b) and (c) comes only from
  *K*<sub>out</sub>.

## References

1. T. Okuda and Y. Kuramoto, "Mutual entrainment between populations of
   coupled oscillators", *Progress of Theoretical Physics* (1991).
2. E. Montbrió, J. Kurths and B. Blasius, "Synchronization of two
   interacting populations of oscillators", *Phys. Rev. E* **70**, 056125
   (2004). [doi:10.1103/PhysRevE.70.056125](https://doi.org/10.1103/PhysRevE.70.056125)
3. E. Barreto, B. Hunt, E. Ott and P. So, "Synchronization in networks of
   networks: the onset of coherent collective behavior in systems of
   interacting populations of heterogeneous oscillators", *Phys. Rev. E*
   **77**, 036107 (2008). [doi:10.1103/PhysRevE.77.036107](https://doi.org/10.1103/PhysRevE.77.036107)
4. A. Arenas, A. Díaz-Guilera and C. J. Pérez-Vicente, "Synchronization
   reveals topological scales in complex networks", *Phys. Rev. Lett.*
   **96**, 114102 (2006). [doi:10.1103/PhysRevLett.96.114102](https://doi.org/10.1103/PhysRevLett.96.114102)
5. F. A. Rodrigues, T. K. DM. Peron, P. Ji and J. Kurths, "The Kuramoto
   model in complex networks", *Physics Reports* **610**, 1–98 (2016).
   [doi:10.1016/j.physrep.2015.10.008](https://doi.org/10.1016/j.physrep.2015.10.008)
6. Y. Kuramoto, *Chemical Oscillations, Waves, and Turbulence* (Springer,
   1984). [doi:10.1007/978-3-642-69689-3](https://doi.org/10.1007/978-3-642-69689-3)
7. J. A. Acebrón, L. L. Bonilla, C. J. Pérez Vicente, F. Ritort and
   R. Spigler, "The Kuramoto model: a simple paradigm for synchronization
   phenomena", *Rev. Mod. Phys.* **77**, 137–185 (2005).
   [doi:10.1103/RevModPhys.77.137](https://doi.org/10.1103/RevModPhys.77.137)
8. S. H. Strogatz, "From Kuramoto to Crawford: exploring the onset of
   synchronization in populations of coupled oscillators", *Physica D*
   **143**, 1–20 (2000). [doi:10.1016/S0167-2789(00)00094-4](https://doi.org/10.1016/S0167-2789(00)00094-4)
9. R. Adler, "A study of locking phenomena in oscillators", *Proceedings of
   the IRE* **34**, 351–357 (1946). [doi:10.1109/JRPROC.1946.229930](https://doi.org/10.1109/JRPROC.1946.229930)
10. E. Ott and T. M. Antonsen, "Low dimensional behavior of large systems of
    globally coupled oscillators", *Chaos* **18**, 037113 (2008).
    [doi:10.1063/1.2930766](https://doi.org/10.1063/1.2930766)
