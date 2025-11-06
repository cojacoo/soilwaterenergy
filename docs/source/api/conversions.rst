Conversion Functions
====================

Core conversion functions for transforming between water content (θ), matric potential (ψ), and hydraulic conductivity (K).

Basic Conversions
-----------------

.. autofunction:: soilhydro.theta_to_psi

.. autofunction:: soilhydro.psi_to_theta

.. autofunction:: soilhydro.theta_to_ku

.. autofunction:: soilhydro.psi_to_ku

.. autofunction:: soilhydro.ku_to_theta

.. autofunction:: soilhydro.ku_to_psi

Combined Calculations
---------------------

.. autofunction:: soilhydro.calculate_properties

.. autofunction:: soilhydro.get_components

Derived Properties
------------------

.. autofunction:: soilhydro.water_capacity

.. autofunction:: soilhydro.diffusivity

Notes
-----

- All functions support both scalar and array inputs
- Temperature parameter affects film flow and vapor transport (PDI models)
- Components breakdown is only available for PDI and bimodal models
- Units parameter controls input/output unit system ('hydro' or 'SI')

Examples
--------

Basic Conversion
^^^^^^^^^^^^^^^^

.. code-block:: python

   import soilhydro as sh

   # Simple conversion
   psi = sh.theta_to_psi(theta=0.25, model='vg', soil='loam')
   print(f"ψ = {psi:.2f} cm")

With Custom Parameters
^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   params = {'thr': 0.05, 'ths': 0.40, 'alpha': 3.0, 'n': 1.5}
   ku = sh.theta_to_ku(theta=0.20, model='vg', **params)

Array Operations
^^^^^^^^^^^^^^^^

.. code-block:: python

   import numpy as np

   theta_array = np.linspace(0.1, 0.4, 10)
   psi_array = sh.theta_to_psi(theta_array, model='vg', soil='loam')

See Also
--------

- :doc:`../theory/overview` - Theoretical background
- :doc:`../quickstart` - Quick start guide
- :doc:`parameters` - Parameter management functions
