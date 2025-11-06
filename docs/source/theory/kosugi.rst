Kosugi Model
============

Overview
--------

The Kosugi model :cite:p:`Kosugi1996` uses a lognormal pore size distribution to describe soil hydraulic properties. It provides an alternative to the Van Genuchten model with a different mathematical form but similar capabilities.

Water Retention
---------------

The Kosugi retention function is based on the complementary error function:

.. math::

   \Theta(\psi) = Q\left(\frac{\ln(|\psi|/h_m)}{\sigma}\right)

where:
   - Θ is effective saturation
   - Q is the complementary normal distribution function
   - h_m is the median pore radius (in pressure head units) [L]
   - σ is the standard deviation of log-pore-radius [-]

The Q function is defined as:

.. math::

   Q(x) = \frac{1}{2}\text{erfc}\left(\frac{x}{\sqrt{2}}\right) = \frac{1}{2} - \frac{1}{2}\text{erf}\left(\frac{x}{\sqrt{2}}\right)

Parameters
----------

h_m (Median Pressure Head)
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Analogous to 1/α in Van Genuchten model.

**Typical values**: 10 - 1000 cm

**Physical meaning**: The matric potential at 50% effective saturation

σ (Standard Deviation)
^^^^^^^^^^^^^^^^^^^^^^^

Controls the width of the pore size distribution.

**Typical values**: 0.1 - 5.0

**Physical meaning**:
   - Small σ: narrow pore size distribution (uniform pores)
   - Large σ: wide pore size distribution (diverse pores)

Hydraulic Conductivity
-----------------------

Following Mualem's theory:

.. math::

   K(\Theta) = K_s \Theta^l \left[Q\left(\frac{\ln(\Theta)}{\sigma} - \sigma\right)\right]^2

This expression is analogous to the Van Genuchten-Mualem conductivity.

Relationship to Van Genuchten
------------------------------

The Kosugi and Van Genuchten models are mathematically similar and often give comparable results. Approximate parameter relationships:

.. math::

   h_m \approx \frac{1}{\alpha}, \quad \sigma \approx \frac{1}{n-1}

However, these are only rough approximations.

Advantages
----------

- **Physical basis**: Direct connection to lognormal pore size distribution
- **Smooth curves**: No inflection point constraints like VG
- **Good for structured soils**: Often performs well for aggregated soils

Limitations
-----------

- **Numerical evaluation**: Requires error function computation
- **Parameter estimation**: Can be less stable than VG fitting
- **Less common**: Fewer databases and reference values than VG

Usage in SoilHydro
------------------

.. code-block:: python

   import soilhydro as sh

   # Basic conversion
   psi = sh.theta_to_psi(theta=0.25, model='kosugi',
                          hm=100, sigma=1.5, thr=0.05, ths=0.40)

   # With conductivity
   result = sh.calculate_properties(theta=0.25, model='kosugi',
                                     hm=100, sigma=1.5, ks=10, l=0.5)

   # PDI variant
   result_pdi = sh.calculate_properties(theta=0.15, model='pdi_kosugi',
                                         soil='loam')

When to Use
-----------

Consider Kosugi model when:

- Working with structured or aggregated soils
- Van Genuchten shows poor fit
- Physical interpretation of pore size distribution is important
- Comparing different theoretical frameworks

References
----------

.. bibliography::
   :filter: key == 'Kosugi1996'
   :style: plain
