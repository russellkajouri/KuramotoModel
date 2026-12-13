Kuramoto Model
==============

``kuramoto_model`` is a small Python package for simulating the Kuramoto model
of coupled phase oscillators :cite:p:`Kuramoto1975,Kuramoto1984`. It is
written for teaching and for quick numerical experiments: the code is short,
tested, and checked against exact results from the literature.

.. figure:: ../../benchmarks/lorentzian/outcomes/N_5000/reproduce_lorentzian.png
   :width: 100%
   :align: center

   The synchronization transition for :math:`N = 5000` oscillators with
   Lorentzian frequencies, compared with the exact results of Kuramoto and
   of :cite:t:`OttAntonsen2008`.

Features
--------

* Two implementations of the coupling term: the direct all-to-all sum,
  :math:`O(N^2)`, and Kuramoto's mean-field form, :math:`O(N)`.
* A uniform coupling strength or a full coupling matrix, including
  directed coupling (:math:`K_{ij} \neq K_{ji}`).
* User-defined natural frequencies and initial phases, with Gaussian
  frequencies and uniform phases by default.
* Fourth-order Runge–Kutta integration and the order parameter
  :math:`r e^{i\psi}`.
* Benchmarks against theory: runtime scaling and the Lorentzian transition.

Quick example
-------------

.. code-block:: python

   from kuramoto_model import Kuramoto

   model = Kuramoto(n=500, coupling=2.0, seed=1)
   result = model.run(steps=5000, dt=0.01)
   print(f"<r> = {result.mean_r():.3f}")

See :doc:`usage` for installation and more examples.

Citing
------

If you use this package, please cite the original works
:cite:p:`Kuramoto1984,Strogatz2000` and this repository.

.. toctree::
   :maxdepth: 2
   :caption: User guide

   usage
   theory

.. toctree::
   :maxdepth: 2
   :caption: Results

   benchmarks

.. toctree::
   :maxdepth: 1
   :caption: Reference

   api
   references