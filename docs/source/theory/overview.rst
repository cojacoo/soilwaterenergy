Theoretical Overview
====================

Soil Hydraulic Properties
--------------------------

Soil hydraulic properties describe the movement and storage of water in porous media. The three fundamental properties are:

1. **Water Retention Function** θ(ψ)

   The relationship between volumetric water content (θ) and matric potential (ψ). This describes how much water a soil can hold at different suction pressures.

2. **Hydraulic Conductivity Function** K(θ) or K(ψ)

   The ability of soil to conduct water as a function of water content or matric potential. This describes how easily water can flow through the soil.

3. **Water Capacity** C(ψ) = dθ/dψ

   The slope of the retention curve, representing the soil's ability to store or release water per unit change in potential.

Physical Principles
-------------------

Darcy's Law
^^^^^^^^^^^

Water flow in unsaturated soils follows the generalized Darcy's law:

.. math::

   q = -K(\theta) \nabla h

where:
   - q is the water flux [L T⁻¹]
   - K(θ) is the unsaturated hydraulic conductivity [L T⁻¹]
   - h is the hydraulic head [L]

Richards Equation
^^^^^^^^^^^^^^^^^

Combining Darcy's law with mass conservation yields the Richards equation for unsaturated flow:

.. math::

   \frac{\partial \theta}{\partial t} = \nabla \cdot [K(\theta) \nabla h]

This nonlinear partial differential equation is fundamental to unsaturated flow modeling.

Moisture Retention
^^^^^^^^^^^^^^^^^^

The soil water retention curve θ(ψ) is determined by:

- **Capillary forces**: Dominant at moderate suctions (-100 to -15000 cm)
- **Adsorptive forces**: Important at high suctions (< -15000 cm)
- **Pore size distribution**: Controls the shape of the retention curve

Physical Constraints
^^^^^^^^^^^^^^^^^^^^

All hydraulic models must satisfy:

1. **Boundary conditions**:

   .. math::

      \theta_r \leq \theta(\psi) \leq \theta_s

   where θ_r is residual water content and θ_s is saturated water content.

2. **Monotonicity**:

   .. math::

      \frac{d\theta}{d\psi} \geq 0 \quad \text{(as } \psi \text{ becomes less negative)}

3. **Conductivity constraint**:

   .. math::

      0 \leq K(\theta) \leq K_s

   where K_s is saturated hydraulic conductivity.

Model Categories
----------------

SoilHydro implements four categories of hydraulic models:

Classical Models
^^^^^^^^^^^^^^^^

**Van Genuchten-Mualem Model** :cite:p:`vanGenuchten1980,Mualem1976`
   The most widely used model, combining Van Genuchten's retention function with Mualem's conductivity prediction.

   - Simple parameterization (5-6 parameters)
   - Well-validated for many soil types
   - Limited accuracy in dry range

**Kosugi Model** :cite:p:`Kosugi1996`
   Based on lognormal pore size distribution.

   - Physical basis in pore geometry
   - Good performance for structured soils
   - Similar limitations as Van Genuchten in dry range

PDI Models (Peters-Durner-Iden)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**PDI Enhancement** :cite:p:`Peters2013,Peters2021,Iden2021`
   Extensions of classical models to describe complete moisture range.

   - Separates capillary, film, and vapor flow
   - Accurate from saturation to oven-dry
   - Physically-based conductivity in dry range
   - More parameters (9-10) but improved prediction

The PDI framework adds:

.. math::

   K(\psi) = K_{\text{cap}}(\psi) + K_{\text{film}}(\psi) + K_{\text{vapor}}(\psi)

where each component has distinct physical mechanisms.

Bimodal Models
^^^^^^^^^^^^^^

**Dual-Porosity Models** :cite:p:`Durner1994`
   Superposition of two pore systems for structured soils.

   - Represents macropores and matrix pores separately
   - Essential for aggregated/cracked soils
   - Can be combined with PDI framework
   - Highly flexible but more parameters (11-12)

The bimodal approach uses:

.. math::

   \theta(\psi) = w_1 \theta_1(\psi) + w_2 \theta_2(\psi)

where w₁ + w₂ = 1 are weights for each pore system.

Fredlund-Xing Model
^^^^^^^^^^^^^^^^^^^

**Alternative Parameterization**
   Three-parameter function with good dry-range behavior.

   - Flexible shape
   - Good for arid soils
   - Less commonly used than Van Genuchten

Flow Mechanisms
---------------

Capillary Flow
^^^^^^^^^^^^^^

Dominant mechanism in wet to moderately dry soils. Water flows through interconnected liquid-filled pores driven by capillary potential gradients.

**Characteristics:**
   - Dominant when ψ > -10⁴ cm (roughly)
   - Controlled by pore connectivity
   - Temperature-dependent through water viscosity

Film Flow
^^^^^^^^^

Becomes important at high matric potentials (dry soils). Water flows as thin films coating solid particles.

**Characteristics:**
   - Dominant when ψ < -10⁵ cm (roughly)
   - Driven by disjoining pressure
   - Strongly temperature-dependent
   - Described by molecular-level theory :cite:p:`Peters2021`

Vapor Flow
^^^^^^^^^^

Water transport in vapor phase through air-filled pores.

**Characteristics:**
   - Important in very dry soils
   - Driven by vapor pressure gradients
   - Strongly temperature-dependent
   - Typically smallest contribution except at very low θ

Temperature Effects
-------------------

Temperature affects hydraulic properties through:

1. **Water viscosity** μ(T):

   Influences K directly through:

   .. math::

      K(T) = K(T_{\text{ref}}) \frac{\mu(T_{\text{ref}})}{\mu(T)} \frac{\rho(T)}{\rho(T_{\text{ref}})}

2. **Surface tension** σ(T):

   Affects capillary pressure and film flow

3. **Vapor properties**:

   Vapor pressure and diffusion coefficient are strongly T-dependent

SoilHydro automatically accounts for these effects when temperature is specified.

Parameter Estimation
--------------------

Parameters can be obtained through:

**Direct Fitting** :cite:p:`Simunek1998`
   Inverse parameter estimation from measured θ(ψ) and/or K(θ) data.

   - Most accurate when data are available
   - Requires high-quality measurements
   - SoilHydro implements optimized fitting algorithms

**Pedotransfer Functions** :cite:p:`Carsel1988,Schaap2001`
   Estimation from basic soil properties (texture, bulk density, etc.).

   - Useful when measurements unavailable
   - Less accurate than direct fitting
   - Database values provided in SoilHydro for common textures

**Literature Values**
   Published parameters for standard soil textures.

   - Quick initial estimates
   - May not represent site-specific conditions
   - Good for sensitivity analysis

Applications
------------

Soil hydraulic models are essential for:

- **Irrigation management**: Optimizing water application
- **Groundwater recharge**: Predicting infiltration rates
- **Contaminant transport**: Modeling solute movement
- **Climate modeling**: Land-atmosphere exchange
- **Slope stability**: Predicting failure from rainfall
- **Agricultural water use**: Crop water availability
- **Evaporation studies**: Bare soil and vegetated surfaces

Model Selection Guidelines
---------------------------

Choose your model based on:

.. list-table::
   :header-rows: 1
   :widths: 30 30 40

   * - Application
     - Recommended Model
     - Reason
   * - General purpose, wet range
     - Van Genuchten
     - Well-tested, simple, widely accepted
   * - Complete moisture range
     - PDI-VG or PDI-Kosugi
     - Accurate in dry range, includes film flow
   * - Structured/aggregated soils
     - Bimodal-VG
     - Captures dual-porosity structure
   * - Evaporation studies
     - PDI models
     - Essential for dry surface layers
   * - Parameter estimation
     - Van Genuchten
     - Fewer parameters, more robust fitting
   * - Research/validation
     - PDI or Bimodal
     - Most comprehensive physics

References
----------

.. bibliography::
   :filter: cited
   :style: plain
