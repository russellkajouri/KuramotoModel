Benchmarks
==========

Runtime
-------

The mean-field derivative scales as :math:`O(N)` and the direct sum as
:math:`O(N^2)` :cite:p:`Strogatz2000`.

.. figure:: ../../benchmarks/runtime/benchmark_runtime.png
   :width: 90%
   :align: center

   Runtime per step against :math:`N`.

Reproducing the Lorentzian transition
-------------------------------------

For Lorentzian frequencies of half-width :math:`\gamma`, the stationary
order parameter is exact :cite:p:`Kuramoto1984`:

.. math::

   r = \sqrt{1 - K_c/K}, \qquad K_c = 2\gamma.

Its relaxation follows the Ott-Antonsen equation :cite:p:`OttAntonsen2008`:

.. math::

   \dot r = -\gamma r + \frac{K}{2}\left(r - r^3\right).

.. figure:: ../../benchmarks/lorentzian/outcomes/N_5000/reproduce_lorentzian.png
   :width: 90%

   \(a) :math:`\langle r\rangle` against :math:`K`.
   \(b) :math:`r(t)` against the Ott-Antonsen solution.

Run with:

.. code-block:: bash

   python benchmarks/lorentzian/reproduce_lorentzian.py --n 5000