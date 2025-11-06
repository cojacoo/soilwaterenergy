Examples
========

Practical examples demonstrating SoilHydro applications.

.. toctree::
   :maxdepth: 2
   :caption: Example Gallery

   basic_conversions
   retention_curves
   conductivity_functions
   parameter_fitting
   pdi_components
   bimodal_soils
   temperature_dependence

Basic Conversions
-----------------

Simple examples of converting between hydraulic variables.

**Example**: Basic θ → ψ → K conversions for different soil types

Retention Curves
----------------

Plotting and analyzing water retention curves.

**Example**: Comparing Van Genuchten and Kosugi retention curves for loam soil

Conductivity Functions
----------------------

Visualizing hydraulic conductivity functions.

**Example**: K(θ) and K(ψ) for different models and textures

Parameter Fitting
-----------------

Fitting model parameters to measured data.

**Example**: Inverse estimation from evaporation experiment data

PDI Components
--------------

Analyzing capillary, film, and vapor flow contributions.

**Example**: Component breakdown across moisture range for PDI-VG model

Bimodal Soils
-------------

Working with structured soils using bimodal models.

**Example**: Fitting bimodal Van Genuchten to aggregated clay data

Temperature Dependence
----------------------

Investigating temperature effects on hydraulic properties.

**Example**: Temperature sensitivity of film flow in dry soils

Complete Workflow
-----------------

End-to-end example:

.. code-block:: python

   import numpy as np
   import soilhydro as sh
   import matplotlib.pyplot as plt

   # 1. Define moisture range
   theta = np.linspace(0.05, 0.45, 50)

   # 2. Calculate hydraulic properties
   psi = sh.theta_to_psi(theta, model='pdi_vg', soil='loam')
   ku = sh.theta_to_ku(theta, model='pdi_vg', soil='loam')

   # 3. Plot retention and conductivity curves
   fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

   # Retention curve
   ax1.semilogx(psi, theta)
   ax1.set_xlabel('Matric Potential |ψ| [cm]')
   ax1.set_ylabel('Water Content θ [-]')
   ax1.set_title('Water Retention Curve')
   ax1.grid(True, alpha=0.3)
   ax1.invert_xaxis()  # Convention: show wet on right

   # Conductivity function
   ax2.loglog(psi, ku)
   ax2.set_xlabel('Matric Potential |ψ| [cm]')
   ax2.set_ylabel('Hydraulic Conductivity K [cm/d]')
   ax2.set_title('Conductivity Function')
   ax2.grid(True, alpha=0.3)
   ax2.invert_xaxis()

   plt.tight_layout()
   plt.savefig('hydraulic_functions.png', dpi=150)
   plt.show()

*(Note: Full examples with detailed explanations would be in separate files)*
