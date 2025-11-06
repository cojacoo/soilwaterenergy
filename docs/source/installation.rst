Installation
============

Requirements
------------

SoilHydro requires Python 3.8 or later and the following packages:

- **NumPy** >= 1.20.0 (numerical computations)
- **SciPy** >= 1.7.0 (optimization and special functions)

Optional dependencies for enhanced functionality:

- **Matplotlib** >= 3.3.0 (for plotting examples)
- **Pandas** >= 1.3.0 (for data handling in examples)

Installation Methods
--------------------

From PyPI (Recommended)
^^^^^^^^^^^^^^^^^^^^^^^

Install the latest stable release:

.. code-block:: bash

   pip install soilhydro

From Source
^^^^^^^^^^^

Clone the repository and install:

.. code-block:: bash

   git clone https://github.com/soilhydro/soilhydro.git
   cd soilhydro
   pip install -e .

Development Installation
^^^^^^^^^^^^^^^^^^^^^^^^

For development with all dependencies:

.. code-block:: bash

   git clone https://github.com/soilhydro/soilhydro.git
   cd soilhydro
   pip install -e ".[dev]"

This installs additional tools for testing and documentation.

Verifying Installation
----------------------

Test that installation was successful:

.. code-block:: python

   import soilhydro as sh
   print(sh.__version__)

   # Run a simple calculation
   psi = sh.theta_to_psi(theta=0.25, model='vg', soil='loam')
   print(f"Matric potential: {psi:.2f} cm")

If this runs without errors, the installation was successful!

Troubleshooting
---------------

ImportError: No module named 'soilhydro'
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Ensure soilhydro is installed in the current Python environment:

.. code-block:: bash

   pip list | grep soilhydro

If not found, install with ``pip install soilhydro``.

NumPy/SciPy Errors
^^^^^^^^^^^^^^^^^^

If you encounter errors related to NumPy or SciPy:

.. code-block:: bash

   pip install --upgrade numpy scipy

Platform-Specific Notes
-----------------------

Windows
^^^^^^^

On Windows, you may need to install Microsoft Visual C++ Build Tools if installing from source.

macOS
^^^^^

If using macOS with M1/M2 chips, ensure you're using a compatible Python build (either native ARM or x86_64 with Rosetta).

Linux
^^^^^

On Linux systems, you may need to install development packages:

.. code-block:: bash

   # Debian/Ubuntu
   sudo apt-get install python3-dev

   # Red Hat/Fedora
   sudo dnf install python3-devel

Virtual Environments
--------------------

We recommend using virtual environments to avoid dependency conflicts.

Using venv
^^^^^^^^^^

.. code-block:: bash

   python -m venv soilhydro-env
   source soilhydro-env/bin/activate  # On Windows: soilhydro-env\Scripts\activate
   pip install soilhydro

Using conda
^^^^^^^^^^^

.. code-block:: bash

   conda create -n soilhydro python=3.10
   conda activate soilhydro
   pip install soilhydro

Next Steps
----------

- Continue to :doc:`quickstart` for your first calculations
- See :doc:`user_guide/index` for detailed usage examples
- Explore :doc:`examples/index` for practical applications
