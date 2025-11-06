Parameter Management
====================

Functions for managing soil hydraulic parameters.

Soil Database
-------------

.. autofunction:: soilhydro.get_soil_parameters

.. autofunction:: soilhydro.list_soil_types

.. autofunction:: soilhydro.list_models

Parameter Validation
--------------------

.. autofunction:: soilhydro.validate_parameters

Bimodal Parameters
------------------

.. autofunction:: soilhydro.create_bimodal_vg_parameters

.. autofunction:: soilhydro.create_bimodal_kosugi_parameters

.. autofunction:: soilhydro.get_example_bimodal_parameters

Examples
--------

Retrieving Soil Parameters
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   import soilhydro as sh

   # Get parameters from database
   params = sh.get_soil_parameters('loam')
   print(params)
   # {'thr': 0.078, 'ths': 0.43, 'alpha': 3.6, 'n': 1.56, ...}

   # List available soils
   soils = sh.list_soil_types()
   print(f"{len(soils)} soil types available")

Creating Bimodal Parameters
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Create bimodal parameters from two pore systems
   params = sh.create_bimodal_vg_parameters(
       matrix_params={'alpha': 1.0, 'n': 1.3},
       macro_params={'alpha': 10.0, 'n': 2.5},
       w_macro=0.20,
       thr=0.05,
       ths=0.45
   )

   # Or get example parameters
   params = sh.get_example_bimodal_parameters('structured_loam', 'bimodal_vg')

Validating Parameters
^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Check if parameters are physically valid
   try:
       sh.validate_parameters('vg', **params)
       print("Parameters are valid")
   except ValueError as e:
       print(f"Invalid parameters: {e}")

See Also
--------

- :doc:`../theory/overview` - Parameter definitions and meanings
- :doc:`fitting` - Parameter estimation from data
