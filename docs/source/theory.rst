Theory
======

The Kuramoto model
------------------

The Kuramoto model :cite:p:`Kuramoto1975,Kuramoto1984` describes :math:`N`
phase oscillators with phases :math:`\varphi_i` and natural frequencies
:math:`\omega_i`, coupled through the sine of their phase differences:

.. math::

   \frac{d\varphi_i}{dt} = \omega_i
   + \frac{1}{N-1} \sum_{j \neq i} K_{ij} \sin(\varphi_j - \varphi_i),
   \qquad i = 1, \dots, N.

:math:`K_{ij}` is the effect of oscillator :math:`j` on oscillator
:math:`i`: row :math:`i` is influenced and column :math:`j` is influencing.
The matrix need not be symmetric, so :math:`K_{ij} \neq K_{ji}` describes
directed coupling. The diagonal is ignored. With a single value
:math:`K_{ij} = K`, the model reduces to the classical all-to-all model.

The sum is normalized by :math:`N-1`, the number of neighbours of each
oscillator. Many references use :math:`1/N` instead; for large :math:`N`
the two coincide, and a coupling :math:`K` in the theory corresponds to
:math:`K (N-1)/N` in this package.

Order parameter
---------------

The collective state is measured by the complex order parameter

.. math::

   r\, e^{i\psi} = \frac{1}{N} \sum_{j=1}^{N} e^{i\varphi_j},

where :math:`0 \le r \le 1` is the degree of synchronization and
:math:`\psi` the mean phase. Incoherent phases give :math:`r \approx 0`
(of order :math:`1/\sqrt{N}` at finite :math:`N`), and full phase locking
gives :math:`r = 1`.

Mean-field form
---------------

For uniform coupling, expanding
:math:`\sin(\varphi_j - \varphi_i) = \sin\varphi_j \cos\varphi_i - \cos\varphi_j \sin\varphi_i`
turns the double sum into two single sums :cite:p:`Kuramoto1984,Strogatz2000`:

.. math::

   \frac{d\varphi_i}{dt} = \omega_i + \frac{K}{N-1}
   \left[ \cos\varphi_i \sum_{j} \sin\varphi_j
        - \sin\varphi_i \sum_{j} \cos\varphi_j \right].

The term :math:`j = i` cancels, so the sums can run over all :math:`j`.
Since both sums are the same for every :math:`i`, the cost drops from
:math:`O(N^2)` to :math:`O(N)`. Written with the order parameter, this is
the familiar form

.. math::

   \frac{d\varphi_i}{dt} = \omega_i + \frac{N K}{N-1}\, r \sin(\psi - \varphi_i):

each oscillator interacts only with the mean field.

For a coupling matrix the same expansion gives

.. math::

   \frac{d\varphi_i}{dt} = \omega_i + \frac{1}{N-1}
   \left[ \cos\varphi_i \,(K \sin\boldsymbol{\varphi})_i
        - \sin\varphi_i \,(K \cos\boldsymbol{\varphi})_i \right],

which uses two matrix–vector products, :math:`O(N^2)` but much faster than
evaluating :math:`N^2` sines.

Synchronization transition
--------------------------

For :math:`N \to \infty` and a unimodal, symmetric frequency distribution
:math:`g(\omega)`, the incoherent state loses stability at the critical
coupling :cite:p:`Kuramoto1984,Strogatz2000`

.. math::

   K_c = \frac{2}{\pi g(0)}.

Above :math:`K_c`, a cluster of locked oscillators forms and :math:`r`
grows continuously from zero.

* **Gaussian** frequencies with standard deviation :math:`\sigma`:
  :math:`K_c = \sqrt{8/\pi}\,\sigma \approx 1.596\,\sigma`. Here :math:`r(K)`
  follows from a self-consistency equation that is solved numerically.
* **Lorentzian** frequencies,
  :math:`g(\omega) = \gamma / [\pi(\omega^2 + \gamma^2)]`:
  :math:`K_c = 2\gamma`, and the stationary order parameter is exact,

  .. math::

     r = \sqrt{1 - \frac{K_c}{K}}, \qquad K > K_c.

Ott-Antonsen reduction
----------------------

For Lorentzian frequencies, :cite:t:`OttAntonsen2008` showed that the dynamics on
an invariant manifold of phase distributions reduces exactly to a single
equation for the order parameter:

.. math::

   \frac{dr}{dt} = -\gamma r + \frac{K}{2}\left(r - r^3\right).

Its stationary solution recovers :math:`r = \sqrt{1 - 2\gamma/K}`. The
reduction holds only for initial states on the manifold, e.g. phases
drawn from a wrapped Cauchy distribution; uniformly random phases do not
follow the transient exactly.

Time integration
----------------

The equations are integrated with the classical fourth-order Runge–Kutta
method with a fixed step :math:`\Delta t`. Since the oscillators are
coupled, all phases are advanced together in each of the four stages.