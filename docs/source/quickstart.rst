Quick Start Guide
=================

This guide will get you started with SoilHydro in 5 minutes.

Basic Imports
-------------

.. code-block:: python

   import soilhydro as sh
   import numpy as np

Simple Conversions
------------------

Convert Between Hydraulic Variables
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Water content → Matric potential
   theta = 0.25  # volumetric water content [-]
   psi = sh.theta_to_psi(theta, model='vg', soil='loam')
   print(f"ψ = {psi:.2f} cm")  # Output: ψ = 90.80 cm

   # Matric potential → Water content
   psi = 100  # [cm]
   theta = sh.psi_to_theta(psi, model='vg', soil='loam')
   print(f"θ = {theta:.4f}")  # Output: θ = 0.0910

   # Water content → Hydraulic conductivity
   theta = 0.30
   ku = sh.theta_to_ku(theta, model='vg', soil='loam')
   print(f"K = {ku:.2f} cm/d")  # Output: K = 10.54 cm/d

Calculate All Properties at Once
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Get theta, psi, and ku simultaneously
   result = sh.calculate_properties(
       theta=0.25,
       model='vg',
       soil='loam'
   )

   print(f"θ = {result['theta']:.4f}")
   print(f"ψ = {result['psi']:.2f} cm")
   print(f"K = {result['ku']:.2e} cm/d")

Array Inputs
------------

SoilHydro works seamlessly with NumPy arrays:

.. code-block:: python

   # Multiple water contents
   theta_array = np.array([0.10, 0.15, 0.20, 0.25, 0.30])
   psi_array = sh.theta_to_psi(theta_array, model='vg', soil='loam')

   for t, p in zip(theta_array, psi_array):
       print(f"θ = {t:.2f}  →  ψ = {p:.2f} cm")

   # Output:
   # θ = 0.10  →  ψ = 39.25 cm
   # θ = 0.15  →  ψ = 1.78 cm
   # ...

Using Different Models
----------------------

Van Genuchten (Classical)
^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Good for general-purpose modeling, wet range
   result = sh.calculate_properties(theta=0.20, model='vg', soil='sandy_loam')

PDI Models (Complete Range)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Accurate from wet to oven-dry, includes film flow
   result = sh.calculate_properties(
       theta=0.15,
       model='pdi_vg',
       soil='loam',
       components=True  # Get flow component breakdown
   )

   print(f"Total K: {result['ku']:.2e} cm/d")
   if 'components' in result:
       ku_comp = result['components']['ku']
       print(f"  Capillary: {ku_comp['capillary']:.2e} cm/d")
       print(f"  Film: {ku_comp['film']:.2e} cm/d")
       print(f"  Vapor: {ku_comp['vapor']:.2e} cm/d")

Bimodal Models (Structured Soils)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # For aggregated or cracked soils
   params = sh.get_example_bimodal_parameters('structured_loam', 'bimodal_vg')
   result = sh.calculate_properties(theta=0.25, model='bimodal_vg', **params)

Unit Systems
------------

SoilHydro supports both hydrological and SI units:

Hydrological Units (Default)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Default: cm for pressure, cm/d for conductivity
   psi = sh.theta_to_psi(0.25, model='vg', soil='loam', units='hydro')
   print(f"ψ = {psi:.2f} cm")

   ku = sh.theta_to_ku(0.25, model='vg', soil='loam', units='hydro')
   print(f"K = {ku:.2f} cm/d")

SI Units
^^^^^^^^

.. code-block:: python

   # SI: hPa for pressure, m/s for conductivity
   psi_SI = sh.theta_to_psi(0.25, model='vg', soil='loam', units='SI')
   print(f"ψ = {psi_SI:.2f} hPa")

   ku_SI = sh.theta_to_ku(0.25, model='vg', soil='loam', units='SI')
   print(f"K = {ku_SI:.2e} m/s")

Custom Parameters
-----------------

Use Your Own Parameters
^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Instead of soil database, provide custom parameters
   my_params = {
       'thr': 0.05,    # residual water content
       'ths': 0.40,    # saturated water content
       'alpha': 2.5,   # [1/cm]
       'n': 1.8,       # [-]
       'ks': 50.0,     # [cm/d]
       'l': 0.5        # [-]
   }

   psi = sh.theta_to_psi(0.25, model='vg', **my_params)
   print(f"ψ = {psi:.2f} cm with custom parameters")

Parameter Fitting
-----------------

Fit Model to Measured Data
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Measured retention data
   theta_obs = np.array([0.08, 0.12, 0.18, 0.25, 0.32, 0.38])
   psi_obs = np.array([10000, 1000, 100, 30, 10, 3])  # [cm]

   # Fit Van Genuchten parameters
   fitted_params = sh.fit_parameters(
       theta_obs=theta_obs,
       psi_obs=psi_obs,
       model='vg'
   )

   print("Fitted parameters:")
   for key, value in fitted_params.items():
       print(f"  {key} = {value:.4f}")

   # Use fitted parameters for predictions
   theta_pred = sh.psi_to_theta(50, model='vg', **fitted_params)
   print(f"\nPredicted θ at ψ=50 cm: {theta_pred:.4f}")

Temperature Effects
-------------------

.. code-block:: python

   # At 20°C (default)
   K_20 = sh.theta_to_ku(0.20, model='pdi_vg', soil='loam', temperature=20)

   # At 30°C (higher temperature → lower viscosity → higher K)
   K_30 = sh.theta_to_ku(0.20, model='pdi_vg', soil='loam', temperature=30)

   print(f"K at 20°C: {K_20:.2e} cm/d")
   print(f"K at 30°C: {K_30:.2e} cm/d")
   print(f"Ratio: {K_30/K_20:.2f}")  # ~1.3 (30% increase)

Available Soil Types
--------------------

List all pre-defined soil types:

.. code-block:: python

   soils = sh.list_soil_types()
   print(f"Available soils: {len(soils)}")
   print(soils[:5])  # First 5
   # Output: ['sand', 'loamy_sand', 'sandy_loam', 'loam', 'silt_loam']

Available Models
----------------

.. code-block:: python

   models = sh.list_models()
   print("Available models:")
   for model in models:
       print(f"  - {model}")

   # Output:
   #   - vg
   #   - kosugi
   #   - pdi_vg
   #   - pdi_kosugi
   #   - pdi_fx
   #   - bimodal_vg
   #   - bimodal_kosugi

Physical Properties
-------------------

Access temperature-dependent physical properties:

.. code-block:: python

   T = 25.0  # °C

   visc = sh.water_viscosity(T)
   dens = sh.water_density(T)
   surf = sh.surface_tension(T)

   print(f"At {T}°C:")
   print(f"  Viscosity: {visc:.6f} kg/(m·s)")
   print(f"  Density: {dens:.2f} kg/m³")
   print(f"  Surface tension: {surf:.6f} N/m")

Complete Example
----------------

Putting it all together:

.. code-block:: python

   import numpy as np
   import soilhydro as sh

   # Define moisture range
   theta_range = np.linspace(0.05, 0.40, 20)

   # Calculate psi and K for each theta
   print("θ [-]   ψ [cm]      K [cm/d]")
   print("-" * 35)

   for theta in theta_range:
       result = sh.calculate_properties(
           theta=theta,
           model='pdi_vg',
           soil='loam',
           temperature=20.0
       )

       print(f"{theta:.3f}  {result['psi']:8.2f}  {result['ku']:10.2e}")

   # Fit to measured data
   theta_measured = np.array([0.10, 0.15, 0.20, 0.30])
   psi_measured = np.array([1000, 200, 50, 10])

   params = sh.fit_parameters(
       theta_obs=theta_measured,
       psi_obs=psi_measured,
       model='vg'
   )

   print("\nFitted parameters:", params)

Next Steps
----------

- **Detailed usage**: See :doc:`user_guide/index` for comprehensive examples
- **Theory**: Read :doc:`theory/overview` to understand the models
- **API Reference**: Check :doc:`api/conversions` for all available functions
- **Examples**: Explore :doc:`examples/index` for practical applications
