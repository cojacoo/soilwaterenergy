Parameter Fitting
=================

Inverse parameter estimation from measured hydraulic data.

Main Fitting Function
----------------------

.. autofunction:: soilhydro.fit_parameters

Data Binning Utilities
-----------------------

.. autofunction:: soilhydro.bin_hydraulic_data

.. autofunction:: soilhydro.analyze_data_distribution

.. autofunction:: soilhydro.compute_bin_weights

Examples
--------

Basic Fitting
^^^^^^^^^^^^^

.. code-block:: python

   import numpy as np
   import soilhydro as sh

   # Measured retention data
   theta_obs = np.array([0.08, 0.12, 0.18, 0.25, 0.32, 0.38])
   psi_obs = np.array([10000, 1000, 100, 30, 10, 3])

   # Fit Van Genuchten parameters
   params = sh.fit_parameters(
       theta_obs=theta_obs,
       psi_obs=psi_obs,
       model='vg'
   )

   print("Fitted parameters:")
   for key, val in params.items():
       print(f"  {key} = {val:.4f}")

Fitting with Constraints
^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Fix some parameters
   params = sh.fit_parameters(
       theta_obs=theta_obs,
       psi_obs=psi_obs,
       model='vg',
       fix_params={'thr': 0.05, 'ths': 0.40}
   )

   # Custom parameter bounds
   custom_bounds = {
       'alpha': (1.0, 5.0),
       'n': (1.2, 2.0)
   }

   params = sh.fit_parameters(
       theta_obs=theta_obs,
       psi_obs=psi_obs,
       model='vg',
       custom_bounds=custom_bounds
   )

Fitting to Multiple Data Types
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Retention + conductivity data
   theta_obs = np.array([0.10, 0.15, 0.20, 0.25, 0.30])
   psi_obs = np.array([1000, 200, 50, 15, 5])
   ku_obs = np.array([1e-3, 1e-2, 1e-1, 1.0, 10.0])

   params = sh.fit_parameters(
       theta_obs=theta_obs,
       psi_obs=psi_obs,
       ku_obs=ku_obs,
       model='vg'
   )

Data Binning for Non-Uniform Data
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Uneven data distribution
   theta_measured = np.array([0.08, 0.09, 0.095, 0.10, 0.25, 0.30, 0.35])
   psi_measured = np.array([1e5, 8e4, 7e4, 5e4, 100, 50, 20])

   # Bin data to avoid over-weighting dense regions
   theta_binned, psi_binned, weights = sh.bin_hydraulic_data(
       theta_measured,
       psi_measured,
       n_bins=5
   )

   # Fit using binned data with weights
   params = sh.fit_parameters(
       theta_obs=theta_binned,
       psi_obs=psi_binned,
       model='vg',
       weights=weights
   )

PDI Model Fitting
^^^^^^^^^^^^^^^^^

.. code-block:: python

   # Fit PDI model with fixed theory-based parameters
   params = sh.fit_parameters(
       theta_obs=theta_obs,
       psi_obs=psi_obs,
       model='pdi_vg',
       fix_params={
           'af': 2.5,      # Film flow exponent from theory
           'hclip': 5.0    # Small clipping parameter
       }
   )

Notes
-----

- **Data quality**: Fitting quality depends critically on data quality and range
- **Parameter correlation**: Some parameters are highly correlated (e.g., α and n)
- **Initial guess**: Algorithm uses sensible defaults but custom initial guess may help
- **Convergence**: Check that optimization converged successfully
- **Validation**: Always validate fitted parameters against independent data

See Also
--------

- :doc:`../theory/overview` - Parameter meanings and constraints
- :doc:`../user_guide/parameter_estimation` - Detailed fitting guide
- :doc:`parameters` - Parameter validation functions
