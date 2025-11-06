Temperature Effects
===================

Overview
--------

Temperature affects soil hydraulic properties through its influence on water physical properties. SoilHydro automatically accounts for temperature effects when the temperature parameter is specified.

Physical Properties Affected
-----------------------------

Water Viscosity
^^^^^^^^^^^^^^^

Dynamic viscosity decreases with increasing temperature:

.. math::

   \eta(T) = \frac{0.00178}{1 + 0.0337 T + 0.00022 T^2}

where T is temperature in °C and η is in kg/(m·s).

**Impact**: Higher temperatures → lower viscosity → higher conductivity

**Magnitude**: ~2-3% change per °C near 20°C

Water Density
^^^^^^^^^^^^^

Density varies with temperature:

.. math::

   \rho(T) = \frac{a_0 + a_1 T + a_2 T^2 + a_3 T^3 + a_4 T^4 + a_5 T^5}{1 + b T}

where coefficients are tabulated constants and ρ is in kg/m³.

**Impact**: Affects mass-based calculations and vapor transport

**Magnitude**: ~0.02% change per °C near 20°C

Surface Tension
^^^^^^^^^^^^^^^

Surface tension decreases with temperature:

.. math::

   \sigma(T) = 0.001(75.6 - 0.1425 T - 2.38 \times 10^{-4} T^2)

where σ is in N/m.

**Impact**: Affects capillary pressure and film flow

**Magnitude**: ~0.2% change per °C

Vapor Properties
^^^^^^^^^^^^^^^^

Saturated vapor density increases exponentially with temperature:

.. math::

   \rho_{vs}(T) = \frac{0.001}{T_K} \exp\left(31.3716 - \frac{6014.79}{T_K} - 0.00792495 T_K\right)

where T_K = T + 273.16 is absolute temperature.

**Impact**: Major effect on vapor flow

**Magnitude**: ~6% change per °C near 20°C

Hydraulic Conductivity Scaling
-------------------------------

Temperature correction for conductivity:

.. math::

   K(T) = K(T_{\text{ref}}) \frac{\eta(T_{\text{ref}})}{\eta(T)} \frac{\rho(T)}{\rho(T_{\text{ref}})}

This accounts for both viscosity and density changes.

For water at standard conditions (T_ref = 20°C):

.. math::

   K(T) \approx K(20°C) \times 1.03^{(T-20)}

**Rule of thumb**: K increases by ~3% per °C temperature increase.

Film Flow Temperature Dependence
---------------------------------

Film conductivity is strongly temperature-dependent through multiple factors:

.. math::

   c_{\text{film}}(T) \propto \eta(T)^{-1} \cdot \sigma(T)^{3/2} \cdot T^3

The net effect is:

**Magnitude**: ~8-10% change per °C near 20°C

This makes film flow especially sensitive to temperature, which is important for:

- Laboratory evaporation experiments
- Modeling diurnal temperature cycles
- Seasonal variations

Vapor Flow Temperature Dependence
----------------------------------

Vapor conductivity depends on temperature through:

1. **Vapor diffusion coefficient**: D_v ∝ T^2
2. **Saturated vapor density**: ρ_vs ∝ exp(−6000/T)
3. **Kelvin equation**: HR ∝ exp(−1/T)

Combined effect is very strong:

**Magnitude**: ~6-8% change per °C near 20°C

Implementation in SoilHydro
---------------------------

Automatic Temperature Correction
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Temperature is applied automatically when specified:

.. code-block:: python

   import soilhydro as sh

   # At 20°C (default)
   K_20 = sh.theta_to_ku(theta=0.25, model='pdi_vg', soil='loam', temperature=20)

   # At 30°C
   K_30 = sh.theta_to_ku(theta=0.25, model='pdi_vg', soil='loam', temperature=30)

   # Expect K_30 > K_20 by ~30% (10°C × 3% per °C)
   print(f"K ratio (30°C/20°C): {K_30/K_20:.2f}")

Accessing Physical Properties
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Temperature-dependent properties can be accessed directly:

.. code-block:: python

   import soilhydro as sh

   T = 25.0  # °C

   # Water properties
   visc = sh.water_viscosity(T)        # kg/(m·s)
   dens = sh.water_density(T)          # kg/m³
   surf = sh.surface_tension(T)        # N/m

   # Derived factors
   beta = sh.beta_factor(T)            # for capillary conductivity
   cf = sh.film_conductivity_factor(T) # for film flow

   # Physical constants
   constants = sh.get_physical_constants()
   print(constants)

Temperature Range Validity
--------------------------

The temperature corrections are valid for:

**Recommended range**: -10°C to 40°C

**Extended range**: -20°C to 60°C (with caution)

Outside these ranges:

- Empirical correlations may be less accurate
- Phase changes (freezing, boiling) not considered
- Other effects may become important

Applications Requiring Temperature Consideration
-------------------------------------------------

Critical Applications
^^^^^^^^^^^^^^^^^^^^^

1. **Evaporation experiments**

   - Laboratory measurements at controlled T
   - Diurnal temperature cycles affecting evaporation rate
   - Film flow very sensitive to T

2. **Seasonal modeling**

   - Winter vs. summer conductivity
   - Freeze-thaw effects (requires special treatment)

3. **Deep vadose zone**

   - Geothermal gradients
   - 2-3°C increase per 100m depth

4. **Laboratory vs. field**

   - Lab measurements often at 20-25°C
   - Field T varies 0-30°C (temperate) or higher

When Temperature Can Be Ignored
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Temperature effects are minor (<10%) when:

- Temperature variation is small (<5°C)
- Working only in wet range (capillary-dominated)
- Relative comparisons rather than absolute values
- Precision requirements are moderate

Example: Temperature Sensitivity Analysis
------------------------------------------

.. code-block:: python

   import numpy as np
   import soilhydro as sh
   import matplotlib.pyplot as plt

   # Temperature range
   temperatures = np.linspace(5, 35, 7)  # 5°C to 35°C

   # Calculate conductivity at fixed theta for each T
   theta = 0.15  # moderately dry
   K_values = []

   for T in temperatures:
       result = sh.calculate_properties(
           theta=theta,
           model='pdi_vg',
           soil='loam',
           temperature=T,
           components=True
       )
       K_values.append({
           'total': result['ku'],
           'cap': result['components']['ku']['capillary'],
           'film': result['components']['ku']['film'],
           'vapor': result['components']['ku']['vapor']
       })

   # Plot each component vs. temperature
   fig, ax = plt.subplots(figsize=(8, 6))

   K_total = [k['total'] for k in K_values]
   K_cap = [k['cap'] for k in K_values]
   K_film = [k['film'] for k in K_values]
   K_vapor = [k['vapor'] for k in K_values]

   ax.semilogy(temperatures, K_total, 'k-', linewidth=2, label='Total')
   ax.semilogy(temperatures, K_cap, 'b--', label='Capillary')
   ax.semilogy(temperatures, K_film, 'r--', label='Film')
   ax.semilogy(temperatures, K_vapor, 'g--', label='Vapor')

   ax.set_xlabel('Temperature [°C]')
   ax.set_ylabel('Hydraulic Conductivity [cm/d]')
   ax.legend()
   ax.grid(True, alpha=0.3)
   ax.set_title(f'Temperature Dependence at θ = {theta}')

   # Note: Film and vapor components show stronger T-dependence than capillary

Best Practices
--------------

1. **Always specify temperature** when:

   - Working with PDI models (film/vapor important)
   - Comparing lab and field data
   - High precision required
   - Temperature variation > 5°C

2. **Use consistent reference temperature** when:

   - Building parameter databases
   - Comparing different soils
   - Standard is often 20°C or 25°C

3. **Document temperature** in:

   - Published parameters
   - Measurement protocols
   - Model applications

4. **Consider thermal regime** for:

   - Evaporation modeling (diurnal cycles)
   - Seasonal simulations
   - Deep vadose zone flow

References
----------

Physical property formulations follow standard references in soil physics and fluid mechanics. Temperature corrections for hydraulic conductivity are based on :cite:p:`Hopmans1986` and implemented in the PDI framework :cite:p:`Peters2021,Peters2023`.

.. bibliography::
   :filter: cited and (key % 'Hopmans' or key % 'Peters')
   :style: plain
