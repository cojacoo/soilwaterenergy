Van Genuchten-Mualem Model
==========================

Overview
--------

The Van Genuchten-Mualem (VG-M) model :cite:p:`vanGenuchten1980,Mualem1976` is the most widely used parameterization for soil hydraulic properties. It combines Van Genuchten's closed-form water retention function with Mualem's hydraulic conductivity prediction theory.

The model has been extensively validated and is implemented in virtually all soil physics software packages including HYDRUS, SWAP, and many others.

Water Retention Function
-------------------------

The Van Genuchten retention model is:

.. math::

   \Theta(\psi) = \frac{\theta(\psi) - \theta_r}{\theta_s - \theta_r} = \frac{1}{[1 + (\alpha |\psi|)^n]^m}

where:
   - Θ is effective saturation [-]
   - θ is volumetric water content [-]
   - θ_r is residual water content [-]
   - θ_s is saturated water content (porosity) [-]
   - ψ is matric potential [L] (negative in unsaturated soil)
   - α is a scale parameter related to inverse air-entry value [L⁻¹]
   - n is a shape parameter related to pore size distribution [-]
   - m is constrained by m = 1 - 1/n [-]

The m = 1 - 1/n constraint was introduced by Van Genuchten to enable analytical integration for the conductivity function.

Physical Interpretation of Parameters
--------------------------------------

θ_r (Residual Water Content)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

   The water content at which the hydraulic conductivity becomes negligible. Physically represents:

   - Water held in dead-end pores
   - Strongly adsorbed water films
   - Practically immobile water

   **Typical values**: 0.01 - 0.10 for mineral soils, ~0 for sands

θ_s (Saturated Water Content)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

   The porosity of the soil when all pores are filled with water.

   **Typical values**: 0.30 - 0.50 for mineral soils, 0.70 - 0.90 for organic soils

α (Inverse Air-Entry Value)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

   Related to the air-entry value (ψ_ae ≈ 1/α). Controls where the retention curve begins to decrease significantly.

   - Large α: coarse-textured soil (sand), low air-entry value
   - Small α: fine-textured soil (clay), high air-entry value

   **Typical values**: 0.001 - 20 cm⁻¹

   **Physical meaning**:
      The α parameter is approximately the reciprocal of the matric potential at the inflection point of the θ(ψ) curve.

n (Pore Size Distribution Parameter)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

   Controls the slope of the retention curve and relates to pore size distribution uniformity.

   - Large n: narrow pore size distribution (uniform pores), steep curve
   - Small n: wide pore size distribution (diverse pores), gentle curve

   **Typical values**: 1.1 - 3.0 (sand ~2-3, loam ~1.3-1.6, clay ~1.1-1.3)

   **Physical meaning**:
      Related to the standard deviation of the log-pore-size distribution

   **Constraint**: n > 1 (required for physical validity)

Hydraulic Conductivity Function
--------------------------------

The Mualem-Van Genuchten conductivity function is:

.. math::

   K(\Theta) = K_s \Theta^l [1 - (1 - \Theta^{1/m})^m]^2

or in terms of matric potential:

.. math::

   K(\psi) = K_s \frac{[1 - (\alpha |\psi|)^{n-1} (1 + (\alpha |\psi|)^n)^{-m}]^2}{[1 + (\alpha |\psi|)^n]^{m l/2}}

where:
   - K_s is saturated hydraulic conductivity [L T⁻¹]
   - l is a tortuosity parameter [-]

Additional Parameters
---------------------

K_s (Saturated Hydraulic Conductivity)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

   The conductivity when the soil is fully saturated.

   **Typical values**:
      - Sand: 100 - 1000 cm/d
      - Loam: 10 - 100 cm/d
      - Clay: 0.1 - 10 cm/d

   **Note**: K_s can vary by orders of magnitude even within the same texture class due to structure, compaction, and macropores.

l (Tortuosity Parameter)
^^^^^^^^^^^^^^^^^^^^^^^^^

   Accounts for pore connectivity and tortuosity of flow paths.

   **Typical value**: 0.5 (Mualem's original estimate)

   **Observed range**: -2 to +2

   - l = 0.5: average estimate for many soils
   - l < 0: possible for well-connected pore systems
   - l > 0.5: poorly connected pores

   **Sensitivity**: The conductivity function is relatively insensitive to l in the wet range but more sensitive when soil is dry.

Mathematical Properties
-----------------------

Analytical Derivatives
^^^^^^^^^^^^^^^^^^^^^^

Water capacity (slope of retention curve):

.. math::

   C(\psi) = \frac{d\theta}{d\psi} = -\alpha n m (\theta_s - \theta_r) \frac{(\alpha |\psi|)^{n-1}}{[1 + (\alpha |\psi|)^n]^{m+1}}

This is useful for computing soil water diffusivity:

.. math::

   D(\theta) = K(\theta) / C(\psi)

Limiting Behavior
^^^^^^^^^^^^^^^^^

Near saturation (ψ → 0):

.. math::

   \theta \to \theta_s, \quad K \to K_s

At high suction (ψ → -∞):

.. math::

   \theta \to \theta_r, \quad K \to 0

Inflection point:

.. math::

   \psi_{\text{inf}} = -\frac{1}{\alpha} \left(\frac{1}{m}\right)^{1/n}

Advantages and Limitations
---------------------------

Advantages ✓
^^^^^^^^^^^^

1. **Closed-form solution**: Analytical expressions for θ(ψ) and K(θ)
2. **Well-validated**: Extensive testing across many soil types
3. **Widely accepted**: Standard in soil physics and hydrology
4. **Efficient computation**: Fast numerical evaluation
5. **Smooth functions**: Continuous derivatives aid numerical solvers
6. **Parameter estimation**: Relatively robust inverse problem
7. **Physical constraints**: Built-in bounds (θ_r ≤ θ ≤ θ_s)

Limitations ✗
^^^^^^^^^^^^^

1. **Dry range**: Poor representation of K at very low water contents

   - Overestimates conductivity in dry range (ψ < -10⁴ cm)
   - Cannot represent film flow physics
   - Missing vapor transport

2. **Unimodal assumption**: Assumes single pore size distribution

   - Not suitable for structured/aggregated soils with dual porosity
   - Cannot represent macropore flow explicitly

3. **Temperature**: No explicit temperature dependence

   - Must apply corrections externally
   - Important for film and vapor flow

4. **Parameter correlation**: Strong correlation between parameters

   - α and n are highly correlated
   - Can cause fitting instabilities
   - Non-unique parameter sets possible

5. **Residual content**: θ_r is poorly defined empirically

   - Often treated as fitting parameter rather than physical property
   - Can be set to 0 for some applications

Implementation in SoilHydro
---------------------------

Basic Usage
^^^^^^^^^^^

.. code-block:: python

   import soilhydro as sh

   # Using soil database
   psi = sh.theta_to_psi(theta=0.25, model='vg', soil='loam')
   ku = sh.theta_to_ku(theta=0.25, model='vg', soil='sandy_clay')

   # With custom parameters
   params = {
       'thr': 0.078,
       'ths': 0.430,
       'alpha': 3.6,  # [1/cm]
       'n': 1.56,
       'ks': 24.96,   # [cm/d]
       'l': 0.5
   }
   result = sh.calculate_properties(theta=0.25, model='vg', **params)

Parameter Estimation
^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Fit to measured data
   theta_obs = [0.10, 0.15, 0.20, 0.25, 0.30]
   psi_obs = [1000, 300, 100, 30, 10]  # [cm]

   params = sh.fit_parameters(
       theta_obs=theta_obs,
       psi_obs=psi_obs,
       model='vg',
       fix_params={'thr': 0.05, 'ths': 0.40}  # Optional: fix some parameters
   )

Typical Parameter Values
-------------------------

Based on Carsel & Parrish (1988) :cite:p:`Carsel1988`:

.. list-table:: Van Genuchten Parameters for USDA Texture Classes
   :header-rows: 1
   :widths: 15 12 12 12 12 12 12

   * - Texture
     - θ_r
     - θ_s
     - α [cm⁻¹]
     - n
     - K_s [cm/d]
     - l
   * - Sand
     - 0.045
     - 0.430
     - 14.5
     - 2.68
     - 712.8
     - 0.5
   * - Loamy Sand
     - 0.057
     - 0.410
     - 12.4
     - 2.28
     - 350.2
     - 0.5
   * - Sandy Loam
     - 0.065
     - 0.410
     - 7.5
     - 1.89
     - 106.1
     - 0.5
   * - Loam
     - 0.078
     - 0.430
     - 3.6
     - 1.56
     - 24.96
     - 0.5
   * - Silt Loam
     - 0.067
     - 0.450
     - 2.0
     - 1.41
     - 10.8
     - 0.5
   * - Sandy Clay Loam
     - 0.100
     - 0.390
     - 5.9
     - 1.48
     - 31.44
     - 0.5
   * - Clay Loam
     - 0.095
     - 0.410
     - 1.9
     - 1.31
     - 6.24
     - 0.5
   * - Silty Clay Loam
     - 0.089
     - 0.430
     - 1.0
     - 1.23
     - 1.68
     - 0.5
   * - Sandy Clay
     - 0.100
     - 0.380
     - 2.7
     - 1.23
     - 2.88
     - 0.5
   * - Silty Clay
     - 0.070
     - 0.360
     - 0.5
     - 1.09
     - 0.48
     - 0.5
   * - Clay
     - 0.068
     - 0.380
     - 0.8
     - 1.09
     - 4.80
     - 0.5

**Note**: These are average values; actual parameters can vary significantly within texture classes.

When to Use Van Genuchten
--------------------------

**Recommended for:**

- Standard vadose zone modeling in wet to moderate moisture range
- Initial parameter estimation from texture
- Applications where computational efficiency is important
- Teaching and basic research
- Parameter databases and pedotransfer functions

**Consider alternatives when:**

- Modeling dry soil conditions (ψ < -10⁴ cm) → use PDI models
- Working with structured/aggregated soils → use bimodal models
- Film flow is important (evaporation, very dry soils) → use PDI models
- Vapor transport is significant → use PDI models

References
----------

.. bibliography::
   :filter: cited and (key % 'vanGenuchten' or key % 'Mualem' or key % 'Carsel')
   :style: plain
