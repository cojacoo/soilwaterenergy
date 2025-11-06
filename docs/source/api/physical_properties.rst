Physical Properties
===================

Temperature-dependent physical properties of water and soil-water interactions.

Water Properties
----------------

.. autofunction:: soilhydro.water_viscosity

.. autofunction:: soilhydro.water_density

.. autofunction:: soilhydro.surface_tension

Flow Components
---------------

.. autofunction:: soilhydro.vapor_conductivity

.. autofunction:: soilhydro.film_conductivity_factor

.. autofunction:: soilhydro.beta_factor

.. autofunction:: soilhydro.kelvin_equation_factor

Physical Constants
------------------

.. autofunction:: soilhydro.get_physical_constants

Examples
--------

Temperature-Dependent Properties
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   import soilhydro as sh
   import numpy as np

   # Temperature range
   temps = np.arange(10, 35, 5)  # 10-30°C

   for T in temps:
       visc = sh.water_viscosity(T)
       dens = sh.water_density(T)
       surf = sh.surface_tension(T)
       print(f"T={T}°C: η={visc:.6f} kg/(m·s), ρ={dens:.2f} kg/m³")

Physical Constants
^^^^^^^^^^^^^^^^^^

.. code-block:: python

   constants = sh.get_physical_constants()

   for name, info in constants.items():
       print(f"{name}: {info['value']} {info['units']}")
       print(f"  {info['description']}")

See Also
--------

- :doc:`../theory/temperature_effects` - Temperature effects on hydraulic properties
- :doc:`../theory/pdi_models` - PDI models using film flow
