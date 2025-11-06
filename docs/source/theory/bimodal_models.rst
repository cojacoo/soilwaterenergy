Bimodal Models
==============

Overview
--------

Bimodal (dual-porosity) models :cite:p:`Durner1994,Priesack1991` represent soils with two distinct pore systems by superimposing two retention and conductivity functions. This is essential for structured, aggregated, or cracked soils where matrix and macropore systems behave differently.

Concept
-------

Many soils exhibit dual-porosity structure:

- **Matrix pores**: Small pores within aggregates (micropores)
- **Structural pores**: Large pores between aggregates (macropores)

Examples include:

- Aggregated clay soils
- Structured loams
- Cracked soils
- Soils with root channels or earthworm burrows

Mathematical Formulation
------------------------

Water Retention
^^^^^^^^^^^^^^^

The bimodal retention function is a weighted sum:

.. math::

   \theta(\psi) = w_1 \theta_1(\psi) + w_2 \theta_2(\psi)

where:
   - w₁, w₂ are weights (w₁ + w₂ = 1)
   - θ₁(ψ) is retention for first pore system
   - θ₂(ψ) is retention for second pore system

For bimodal Van Genuchten:

.. math::

   \theta(\psi) = \theta_r + (\theta_s - \theta_r)\left[w_1 \frac{1}{[1 + (\alpha_1|\psi|)^{n_1}]^{m_1}} +
   w_2 \frac{1}{[1 + (\alpha_2|\psi|)^{n_2}]^{m_2}}\right]

Hydraulic Conductivity
^^^^^^^^^^^^^^^^^^^^^^^

Following Durner's approach:

.. math::

   K(\psi) = K_s \sum_{i=1}^{2} w_i \Theta_i^l [1 - (1 - \Theta_i^{1/m_i})^{m_i}]^2

where each pore system contributes independently.

Parameters
----------

Bimodal models require parameters for each pore system:

Bimodal Van Genuchten
^^^^^^^^^^^^^^^^^^^^^

**12 parameters**: thr, ths, alpha1, n1, alpha2, n2, w2, h0, taus, tautort, hclip, af

- alpha1, n1: Parameters for first pore system
- alpha2, n2: Parameters for second pore system
- w2: Weight of second pore system (w1 = 1 - w2)

Bimodal Kosugi
^^^^^^^^^^^^^^

**12 parameters**: thr, ths, hm1, sigma1, hm2, sigma2, w2, h0, taus, tautort, hclip, af

Subscript Conventions
---------------------

.. warning::

   **IMPORTANT**: There is NO universal convention for which pore system gets subscript "1" vs. "2"!

   Different implementations use different conventions:

   - Some: 1 = matrix (small α), 2 = macropores (large α)
   - Others: 1 = macropores (large α), 2 = matrix (small α)
   - Literature varies by author

   **SoilHydro does not enforce ordering** - you can define parameters in either convention. The optimizer will fit both systems without assuming a specific ordering.

Physical Interpretation
-----------------------

w₂ (Weight Parameter)
^^^^^^^^^^^^^^^^^^^^^

**Typical range**: 0.05 - 0.95 (avoid extremes)

**Physical meaning**:
   - Fraction of total porosity in second pore system
   - w₂ = 0.2 means 20% of pores are in system 2

**Sensitivity**: Model is very sensitive to w₂; must be constrained during fitting

Pore System Parameters
^^^^^^^^^^^^^^^^^^^^^^^

The two pore systems should be **distinctly different**:

- **Matrix**: Smaller α (or larger h_m), lower n, holds water at high suctions
- **Macropores**: Larger α (or smaller h_m), higher n, drains quickly

**Rule of thumb**: α₁ and α₂ should differ by factor of 3-10 or more.

If fitted parameters are too similar (ratio < 1.5), the soil may not actually exhibit bimodal behavior, and a unimodal model should be used instead.

Advantages
----------

1. **Structured soils**: Essential for soils with dual porosity
2. **Macropore flow**: Can represent preferential flow paths
3. **Better fits**: Often superior fit quality for aggregated soils
4. **Physical realism**: Matches observed soil structure

Limitations
-----------

1. **Many parameters**: 12 parameters vs. 6 for unimodal VG
2. **Data requirements**: Need high-quality data across full moisture range
3. **Overfitting risk**: Can overfit if data are insufficient
4. **Correlation**: Strong parameter correlations can cause fitting issues
5. **Identifiability**: Difficult to uniquely determine all parameters

Parameter Estimation
--------------------

Recommended Strategy
^^^^^^^^^^^^^^^^^^^^

1. **Start with unimodal fit** to get initial estimates
2. **Fix shared parameters**: thr, ths can often be constrained
3. **Constrain weights**: w₂ typically 0.1-0.4 for most structured soils
4. **Ensure separation**: Add constraints to keep α₁ and α₂ different
5. **Use multi-start optimization**: Multiple initial guesses
6. **Validate physically**: Check that parameters make sense

Example with Custom Bounds
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   import soilhydro as sh

   # Enforce convention: system 1 = matrix (small alpha), system 2 = macro (large alpha)
   custom_bounds = {
       'alpha1': (0.0001, 0.01),   # Matrix: small alpha
       'alpha2': (0.01, 20.0),      # Macro: large alpha
       'w2': (0.05, 0.40),          # Macro weight: 5-40%
       'n1': (1.1, 2.0),
       'n2': (1.5, 5.0)
   }

   params = sh.fit_parameters(
       theta_obs=theta_data,
       psi_obs=psi_data,
       model='bimodal_vg',
       custom_bounds=custom_bounds
   )

Usage in SoilHydro
------------------

With Example Parameters
^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   import soilhydro as sh

   # Get example bimodal parameters
   params = sh.get_example_bimodal_parameters(
       soil_type='structured_loam',
       model='bimodal_vg'
   )

   # Calculate properties
   result = sh.calculate_properties(
       theta=0.25,
       model='bimodal_vg',
       **params
   )

   print(f"Total conductivity: {result['ku']:.2e} cm/d")

Creating Custom Bimodal Parameters
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Helper function to create bimodal parameters from two unimodal sets
   params = sh.create_bimodal_vg_parameters(
       matrix_params={'alpha': 1.0, 'n': 1.3},
       macro_params={'alpha': 10.0, 'n': 2.5},
       w_macro=0.20,  # 20% macropores
       thr=0.05,
       ths=0.45
   )

When to Use Bimodal Models
---------------------------

**Use bimodal models when:**

- Soil has visible aggregation or structure
- Retention curve shows clear dual-porosity signal
- Preferential flow is observed
- Unimodal models show poor fit despite good data
- Working with cracked or structured clay soils

**Use unimodal models when:**

- Soil appears structureless (sands, compacted soils)
- Limited data available
- Fitted bimodal parameters are too similar
- Simplicity is preferred

Typical Applications
--------------------

- **Structured agricultural soils**: Aggregated topsoils
- **Clay soils**: Cracking clays with dual porosity
- **Forest soils**: High organic matter with macropore structure
- **Preferential flow studies**: Rapid drainage through macropores
- **Solute transport**: Modeling bypass flow

Example: Structured Loam
-------------------------

.. code-block:: python

   import numpy as np
   import soilhydro as sh
   import matplotlib.pyplot as plt

   # Unimodal vs. bimodal comparison
   psi = np.logspace(0, 4, 100)

   # Unimodal VG
   theta_uni = sh.psi_to_theta(psi, model='vg', soil='loam')

   # Bimodal VG
   params_bi = sh.get_example_bimodal_parameters('structured_loam', 'bimodal_vg')
   theta_bi = sh.psi_to_theta(psi, model='bimodal_vg', **params_bi)

   # Plot
   plt.semilogx(psi, theta_uni, label='Unimodal VG')
   plt.semilogx(psi, theta_bi, label='Bimodal VG')
   plt.xlabel('|ψ| [cm]')
   plt.ylabel('θ [-]')
   plt.legend()
   plt.grid(True, alpha=0.3)

   # Bimodal curve shows steeper initial drop (macropores draining)
   # followed by gentler slope (matrix retention)

References
----------

.. bibliography::
   :filter: cited and (key % 'Durner' or key % 'Priesack')
   :style: plain
