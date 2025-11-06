SoilHydro Documentation
=======================

**SoilHydro** is a comprehensive Python package for soil hydraulic property modeling and conversions. It implements state-of-the-art soil hydraulic models including Van Genuchten, Kosugi, PDI (Peters-Durner-Iden), and bimodal variants.

.. image:: https://img.shields.io/badge/python-3.8+-blue.svg
   :target: https://www.python.org/downloads/
   :alt: Python Version

.. image:: https://img.shields.io/badge/license-MIT-green.svg
   :target: https://opensource.org/licenses/MIT
   :alt: License

Overview
--------

SoilHydro enables:

- **Direct conversions** between water content (θ), matric potential (ψ), and hydraulic conductivity (K)
- **Multiple hydraulic models**: Van Genuchten, Kosugi, PDI variants, bimodal models
- **Component breakdown**: Separate capillary, film, and vapor flow contributions (PDI models)
- **Temperature dependence**: Automatic correction for water properties
- **Unit flexibility**: Support for both hydrological (cm, cm/d) and SI (hPa, m/s) units
- **Parameter estimation**: Inverse fitting to measured data
- **Soil databases**: Pre-calibrated parameters for common soil textures

Key Features
------------

🌊 **Comprehensive Models**
   Implementation of classical and modern soil hydraulic models with proper physical constraints

🔬 **Scientific Foundation**
   Based on peer-reviewed literature with proper citations and validation

⚡ **Performance**
   Optimized NumPy-based computations for fast array operations

📊 **Flexible I/O**
   Support for both scalar and array inputs with automatic unit conversions

🛠️ **Easy to Use**
   Intuitive API with sensible defaults and extensive documentation

Quick Start
-----------

Installation
^^^^^^^^^^^^

.. code-block:: bash

   pip install soilhydro

Basic Usage
^^^^^^^^^^^

.. code-block:: python

   import soilhydro as sh

   # Convert water content to matric potential
   psi = sh.theta_to_psi(theta=0.25, model='vg', soil='loam')

   # Calculate all hydraulic properties
   result = sh.calculate_properties(theta=0.25, model='pdi_vg', soil='sandy_clay')
   print(f"Matric potential: {result['psi']:.2f} cm")
   print(f"Hydraulic conductivity: {result['ku']:.2e} cm/d")

   # Fit parameters to measured data
   params = sh.fit_parameters(theta_obs, psi_obs, model='vg')

Documentation Contents
----------------------

.. toctree::
   :maxdepth: 2
   :caption: User Guide

   installation
   quickstart
   user_guide/index
   examples/index

.. toctree::
   :maxdepth: 2
   :caption: Scientific Background

   theory/overview
   theory/van_genuchten
   theory/kosugi
   theory/pdi_models
   theory/bimodal_models
   theory/temperature_effects

.. toctree::
   :maxdepth: 2
   :caption: API Reference

   api/conversions
   api/models
   api/parameters
   api/fitting
   api/physical_properties
   api/utilities

.. toctree::
   :maxdepth: 1
   :caption: Additional Resources

   bibliography
   contributing
   changelog
   license

Citation
--------

If you use SoilHydro in your research, please cite:

.. code-block:: bibtex

   @software{soilhydro2024,
     title = {SoilHydro: A Python Package for Soil Hydraulic Property Modeling},
     author = {SoilEnergy Team},
     year = {2024},
     version = {1.0.0},
     url = {https://github.com/soilhydro/soilhydro}
   }

And cite the relevant model papers (see :doc:`bibliography`).

Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
