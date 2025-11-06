PDI Models (Peters-Durner-Iden)
===============================

Overview
--------

The PDI (Peters-Durner-Iden) framework :cite:p:`Peters2013,Peters2021,Iden2021,Peters2023` extends classical hydraulic models to accurately describe the complete moisture range from saturation to oven-dry conditions. This is achieved by separating water flow into three distinct physical mechanisms:

1. **Capillary flow**: Dominant in wet to moderately dry soils
2. **Film flow**: Important in dry soils where water forms thin films on particle surfaces
3. **Vapor flow**: Relevant in very dry soils

The PDI approach can be applied to any base retention model (Van Genuchten, Kosugi, etc.), creating PDI-VG, PDI-Kosugi, and other variants.

Motivation
----------

Classical models like Van Genuchten fail in the dry moisture range because:

- They assume only capillary flow
- They overestimate hydraulic conductivity by orders of magnitude when ψ < -10⁴ cm
- They cannot predict film flow physics
- They ignore vapor transport

PDI models address these limitations while maintaining accuracy in the wet range.

Theoretical Foundation
----------------------

The PDI framework decomposes total hydraulic conductivity as:

.. math::

   K(\psi) = K_{\text{cap}}(\psi) + K_{\text{film}}(\psi) + K_{\text{vapor}}(\psi)

Each component has distinct physical mechanisms and mathematical formulations.

Capillary Conductivity
-----------------------

Capillary conductivity uses the classical Mualem-type formulation but with modifications for the dry range.

For PDI-VG:

.. math::

   K_{\text{cap}}(\psi) = K_s \left(\frac{\Theta_{\text{cap}} - \Theta_{\text{clip}}}{\Theta_s - \Theta_{\text{clip}}}\right)^{\tau_s}
   \left[\frac{1 - (1 - \Theta_{\text{cap}}^{1/m})^m}{1 - (1 - \Theta_s^{1/m})^m}\right]^2

where:
   - K_s is saturated conductivity [L T⁻¹]
   - Θ_cap is effective saturation from capillary retention
   - Θ_s is effective saturation at h_0
   - Θ_clip is clipping parameter to avoid numerical issues
   - τ_s is tortuosity factor [-]
   - m = 1 - 1/n

**Key difference from classical VG**: The conductivity is rescaled using h_0 as the effective saturation point rather than true saturation, improving dry-range behavior.

Film Conductivity
-----------------

Film conductivity describes water flow in thin films adsorbed on particle surfaces. Based on molecular-level theory of thin film flow :cite:p:`Peters2021`:

.. math::

   K_{\text{film}}(\psi) = c_{\text{film}} \cdot |\psi|^{-a_f}

where:
   - c_film is the film conductivity coefficient [L^{(5/2)} T⁻¹]
   - a_f is the film flow exponent, typically 2.5 [-]
   - ψ is matric potential [L] (negative)

**Physical basis**: Film thickness h_film ∝ |ψ|⁻¹/³ (from disjoining pressure theory), and film permeability ∝ h_film³, leading to K_film ∝ |ψ|⁻¹.

**Temperature dependence**: c_film strongly depends on temperature through water viscosity, surface tension, and molecular properties.

For typical soils:

.. math::

   c_{\text{film}}(T) = \frac{8.64 \times 10^9}{15} \frac{2}{3} \pi^{7/3} \eta(T)^{-1} (\rho g)^{-1/6}
   \left(\frac{6}{A_H}\right)^{1/3} \left(\frac{\epsilon \epsilon_0}{2}\right)^{3/2}
   \left(\frac{k_B T}{e Z}\right)^3 h_m^{1/3}

where physical constants are evaluated at temperature T.

Vapor Conductivity
------------------

Vapor conductivity represents isothermal vapor diffusion:

.. math::

   K_{\text{vapor}}(\theta, \psi, T) = D_v(\theta) \frac{M_w g}{R T} \rho_{vs}(T) HR(\psi, T) \frac{1}{\rho_w(T)}

where:
   - D_v is vapor diffusion coefficient in soil [L² T⁻¹]
   - M_w is molecular mass of water [M mol⁻¹]
   - g is gravitational acceleration [L T⁻²]
   - R is universal gas constant [M L² T⁻² mol⁻¹ K⁻¹]
   - T is temperature [K]
   - ρ_vs is saturated vapor density [M L⁻³]
   - HR is relative humidity [-]
   - ρ_w is liquid water density [M L⁻³]

The relative humidity is related to matric potential via the Kelvin equation:

.. math::

   HR(\psi, T) = \exp\left(-\frac{M_w g |\psi|}{R T \rho_w}\right)

PDI Parameters
--------------

In addition to base model parameters (θ_r, θ_s, α, n, K_s), PDI models introduce:

h_0 (Transition Point)
^^^^^^^^^^^^^^^^^^^^^^

   The matric potential where film flow becomes dominant.

   **Typical values**: 10⁵ - 10⁷ cm

   **Physical meaning**: Approximate transition from connected capillary flow to film flow

   **Fitting**: Can be estimated or fixed based on soil texture

τ_s (Tortuosity Factor)
^^^^^^^^^^^^^^^^^^^^^^^^

   Scaling factor for capillary conductivity.

   **Typical values**: 0.01 - 1.0

   **Physical meaning**: Accounts for reduced pore connectivity at low saturations

   **Note**: Different from Mualem's l parameter; affects dry-range scaling

τ_tort (Tortuosity Exponent)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

   Exponent in tortuosity-saturation relationship.

   **Typical values**: -2.0 - 2.0

   **Physical meaning**: Controls how tortuosity changes with saturation

h_clip (Clipping Parameter)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

   Technical parameter to avoid numerical singularities.

   **Typical values**: 0 - 100 cm

   **Physical meaning**: Matric potential where capillary conductivity is truncated

   **Fitting**: Usually fixed at small value (~0-10 cm)

a_f (Film Flow Exponent)
^^^^^^^^^^^^^^^^^^^^^^^^^

   Exponent in the film conductivity function.

   **Typical value**: 2.5 (theoretically derived)

   **Range**: 0.5 - 3.0

   **Physical meaning**: Related to film geometry and disjoining pressure

PDI Model Variants
------------------

PDI-VG (Van Genuchten Base)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Combines Van Genuchten retention with PDI conductivity framework.

**Parameters**: thr, ths, alpha, n, h0, taus, tautort, hclip, af (9 parameters)

.. code-block:: python

   import soilhydro as sh

   result = sh.calculate_properties(
       theta=0.15,
       model='pdi_vg',
       soil='loam',
       components=True  # Get flow component breakdown
   )

   print(f"Total K: {result['ku']:.2e} cm/d")
   print(f"Capillary: {result['components']['ku']['capillary']:.2e} cm/d")
   print(f"Film: {result['components']['ku']['film']:.2e} cm/d")
   print(f"Vapor: {result['components']['ku']['vapor']:.2e} cm/d")

PDI-Kosugi
^^^^^^^^^^

Combines Kosugi lognormal retention with PDI conductivity.

**Parameters**: thr, ths, hm, sigma, h0, taus, tautort, hclip, af (9 parameters)

**Advantages**:
   - Better for some structured soils
   - Physical basis in pore geometry

PDI-FX (Fredlund-Xing)
^^^^^^^^^^^^^^^^^^^^^^^

Uses Fredlund-Xing retention as base model.

**Parameters**: thr, ths, afx, nfx, mfx, h0, taus, tautort, hclip, af (10 parameters)

**Advantages**:
   - Good dry-range retention behavior
   - Flexible shape

Advantages of PDI Models
-------------------------

1. **Complete moisture range**: Accurate from saturation to oven-dry

   - Classical VG valid for ψ > -10⁴ cm
   - PDI valid for ψ down to -10⁷ cm or lower

2. **Physical mechanisms**: Separates flow components

   - Enables process understanding
   - Each component can be analyzed separately
   - Useful for evaporation studies

3. **Temperature-dependent**: Explicit temperature corrections

   - Important for field conditions
   - Essential for laboratory evaporation experiments
   - Accounts for viscosity, surface tension, vapor pressure

4. **Predictive power**: Can predict K from retention

   - Better prediction than classical models in dry range
   - Reduces number of measurements needed
   - Useful when K measurements unavailable

5. **Evaporation modeling**: Essential for bare soil evaporation

   - Captures transition from capillary to film-dominated flow
   - Explains observed evaporation rates in dry soils

Limitations and Considerations
-------------------------------

1. **More parameters**: 9-10 vs. 5-6 for classical models

   - Requires more data for fitting
   - Potential for overfitting with limited data
   - Some parameters can be fixed based on theory

2. **Complexity**: More complex equations

   - Slightly slower computation
   - More difficult to implement
   - Requires understanding of multiple flow mechanisms

3. **Parameter correlation**: Some parameters strongly correlated

   - h_0 and τ_s can be difficult to separate
   - May require fixing some parameters

4. **Data requirements**: Full benefit requires dry-range data

   - Standard measurements often don't extend to dry range
   - Evaporation experiments or WP4C needed for ψ < -10⁴ cm

Parameter Estimation Strategy
------------------------------

**Recommended approach**:

1. **Fix theoretically-based parameters**:

   - a_f = 2.5 (from film flow theory)
   - h_clip = 0-10 cm (small value to avoid singularity)

2. **Estimate from wet-range data**:

   - θ_r, θ_s, α, n from retention curve (ψ > -100 cm)
   - K_s from saturated measurements

3. **Fit dry-range parameters**:

   - h_0, τ_s from dry retention and/or conductivity data
   - τ_tort can often be fixed at 0

4. **Use evaporation experiments** for validation:

   - Cumulative evaporation very sensitive to film conductivity
   - Provides integrated test of model performance

Example: Comparison with Classical VG
--------------------------------------

.. code-block:: python

   import numpy as np
   import soilhydro as sh
   import matplotlib.pyplot as plt

   # Matric potential range
   psi = np.logspace(0, 6, 100)  # 1 to 10^6 cm

   # Calculate K with both models
   K_vg = sh.psi_to_ku(psi, model='vg', soil='loam')
   K_pdi = sh.psi_to_ku(psi, model='pdi_vg', soil='loam')

   # Plot
   plt.figure(figsize=(8, 6))
   plt.loglog(psi, K_vg, label='VG (classical)')
   plt.loglog(psi, K_pdi, label='PDI-VG')
   plt.axvline(1e4, color='k', linestyle='--', alpha=0.5, label='~10⁴ cm')
   plt.xlabel('Matric Potential |ψ| [cm]')
   plt.ylabel('Hydraulic Conductivity [cm/d]')
   plt.legend()
   plt.grid(True, alpha=0.3)
   plt.title('Classical VG vs. PDI-VG')

   # Note the divergence at high suctions (ψ > 10^4 cm)

Applications
------------

PDI models are particularly important for:

**Evaporation Studies**
   - Bare soil evaporation :cite:p:`Iden2021`
   - Stage 2 evaporation where film flow dominates
   - Laboratory evaporation experiments

**Dry Soil Processes**
   - Root water uptake at high suctions
   - Vapor transport in arid environments
   - Desiccation cracking

**Method Development**
   - Extended evaporation method :cite:p:`Peters2023`
   - Determination of complete hydraulic functions
   - Validation of hydraulic property measurements

**Research Applications**
   - Detailed process understanding
   - Component analysis of flow mechanisms
   - Temperature effect studies

When to Use PDI Models
-----------------------

**Use PDI models when:**

- Working in dry moisture range (ψ < -10⁴ cm)
- Modeling bare soil evaporation
- Temperature effects are important
- Understanding flow mechanisms is needed
- Complete hydraulic characterization required

**Use classical models when:**

- Only wet range modeling needed (ψ > -100 cm)
- Computational efficiency is critical
- Limited data available for fitting
- Standard applications (irrigation, drainage)

Implementation Example
-----------------------

Complete workflow:

.. code-block:: python

   import soilhydro as sh
   import numpy as np

   # 1. Calculate with database parameters
   result = sh.calculate_properties(
       theta=0.15,
       model='pdi_vg',
       soil='loam',
       temperature=20.0,
       components=True
   )

   # 2. Examine flow components
   ku_total = result['ku']
   ku_cap = result['components']['ku']['capillary']
   ku_film = result['components']['ku']['film']
   ku_vapor = result['components']['ku']['vapor']

   print(f"At θ = 0.15:")
   print(f"  Total K = {ku_total:.2e} cm/d")
   print(f"  Capillary = {ku_cap:.2e} cm/d ({100*ku_cap/ku_total:.1f}%)")
   print(f"  Film = {ku_film:.2e} cm/d ({100*ku_film/ku_total:.1f}%)")
   print(f"  Vapor = {ku_vapor:.2e} cm/d ({100*ku_vapor/ku_total:.1f}%)")

   # 3. Parameter fitting to measured data
   theta_obs = np.array([0.05, 0.10, 0.15, 0.20, 0.25, 0.30])
   psi_obs = np.array([1e6, 1e5, 1e4, 1e3, 1e2, 10])  # Wide range!

   params_fit = sh.fit_parameters(
       theta_obs=theta_obs,
       psi_obs=psi_obs,
       model='pdi_vg',
       fix_params={'af': 2.5, 'hclip': 5.0}  # Fix theory-based params
   )

   print("\nFitted parameters:")
   for key, val in params_fit.items():
       print(f"  {key} = {val:.4f}")

References
----------

.. bibliography::
   :filter: cited and (key % 'Peters' or key % 'Iden')
   :style: plain
