Bibliography
============

This page lists all scientific references cited in the documentation.

Complete Reference List
------------------------

.. bibliography::
   :all:
   :style: plain

Key Papers by Topic
-------------------

Foundational Models
^^^^^^^^^^^^^^^^^^^

**Van Genuchten-Mualem**
   :cite:t:`vanGenuchten1980` introduced the closed-form retention equation that bears his name, enabling analytical solutions for many problems.

   :cite:t:`Mualem1976` developed the predictive conductivity theory used in combination with Van Genuchten's retention function.

**Kosugi Lognormal Model**
   :cite:t:`Kosugi1996` derived the lognormal pore size distribution model as an alternative to Van Genuchten.

PDI Framework
^^^^^^^^^^^^^

**Original PDI Theory**
   :cite:t:`Peters2013` introduced the PDI framework for modeling the complete moisture range including film flow.

**Predictive Conductivity**
   :cite:t:`Peters2021` presented the theory for predicting absolute hydraulic conductivity from retention data alone, including molecular-level film flow.

**Experimental Methods**
   :cite:t:`Iden2021` demonstrated the identifiability of hydraulic conductivity in the dry range from evaporation experiments.

   :cite:t:`Peters2023` extended the HYPROP method for long-term conductivity measurements at low water contents.

Bimodal Models
^^^^^^^^^^^^^^

**Dual-Porosity Theory**
   :cite:t:`Durner1994` developed the superposition approach for bimodal hydraulic functions in structured soils.

   :cite:t:`Priesack1991` provided closed-form expressions for multi-modal conductivity functions.

Parameter Databases
^^^^^^^^^^^^^^^^^^^

**USDA Texture Classes**
   :cite:t:`Carsel1988` compiled the widely-used parameter database for 12 USDA texture classes.

**Pedotransfer Functions**
   :cite:t:`Schaap2001` developed ROSETTA, a hierarchical pedotransfer function system.

Film and Vapor Flow
^^^^^^^^^^^^^^^^^^^^

**Thin Film Theory**
   :cite:t:`Tuller1999` analyzed adsorption and capillary condensation in angular pores.

   :cite:t:`Lebeau2001` presented a capillary and thin film flow model for unsaturated conductivity.

Numerical Methods
^^^^^^^^^^^^^^^^^

**Optimization**
   :cite:t:`Marquardt1963` introduced the Levenberg-Marquardt algorithm used in parameter estimation.

   :cite:t:`Press2007` provides comprehensive coverage of numerical methods implemented in soil hydraulics.

Validation Studies
^^^^^^^^^^^^^^^^^^

**Evaporation Method**
   :cite:t:`Simunek1998` analyzed parameter estimation using the evaporation method.

   :cite:t:`Wendroth1993` reevaluated the evaporation method for determining hydraulic functions.

How to Cite SoilHydro
---------------------

If you use SoilHydro in your research, please cite the package and the relevant model papers.

**Package Citation**:

.. code-block:: bibtex

   @software{soilhydro2024,
     title = {SoilHydro: A Python Package for Soil Hydraulic Property Modeling},
     author = {SoilEnergy Team},
     year = {2024},
     version = {1.0.0},
     url = {https://github.com/soilhydro/soilhydro}
   }

**Model-Specific Citations**:

If you use Van Genuchten model:
   Cite :cite:t:`vanGenuchten1980` and :cite:t:`Mualem1976`

If you use Kosugi model:
   Cite :cite:t:`Kosugi1996`

If you use PDI models:
   Cite :cite:t:`Peters2013` for the framework, and :cite:t:`Peters2021` for conductivity prediction

If you use bimodal models:
   Cite :cite:t:`Durner1994`

If you use parameter database:
   Cite :cite:t:`Carsel1988` for USDA texture classes

BibTeX Export
-------------

All references are available in BibTeX format in the source file: :download:`references.bib <references.bib>`

References
----------

.. bibliography::
   :all:
   :style: plain
