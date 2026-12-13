Usage
=====

Installation
------------

.. code-block:: bash

   pip install -e .

Quickstart
----------

.. code-block:: python

   from kuramoto_model import Kuramoto

   model = Kuramoto(n=500, coupling=2.0, seed=1)
   result = model.run(steps=5000, dt=0.01)
   print(result.mean_r())