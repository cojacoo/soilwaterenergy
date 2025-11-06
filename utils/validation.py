"""
Input validation utilities for soil hydraulic modeling.

This module provides validation functions for user inputs, model parameters,
and data consistency checks.
"""

import numpy as np

def validate_inputs(theta=None, psi=None, ku=None, model=None, soil=None):
    """
    Validate basic inputs to conversion functions.

    Parameters:
    -----------
    theta : float, array_like, or None
        Water content values
    psi : float, array_like, or None
        Matric potential values
    ku : float, array_like, or None
        Hydraulic conductivity values
    model : str or None
        Model type
    soil : str or None
        Soil type

    Raises:
    -------
    ValueError : If inputs are invalid
    """
    # Validate model
    if model is not None:
        valid_models = [
            'vg', 'kosugi', 'pdi_vg', 'pdi_kosugi', 'pdi_fx',
            'bimodal_vg', 'bimodal_kosugi'
        ]
        if model not in valid_models:
            raise ValueError(f"Unknown model '{model}'. Valid models: {valid_models}")

    # Validate water content
    if theta is not None:
        theta = np.asarray(theta)
        if np.any(theta < 0) or np.any(theta > 1):
            raise ValueError("Water content (theta) must be between 0 and 1")

    # Validate matric potential
    if psi is not None:
        psi = np.asarray(psi)
        if np.any(psi < 0):
            raise ValueError("Matric potential (psi) must be non-negative")

    # Validate hydraulic conductivity
    if ku is not None:
        ku = np.asarray(ku)
        if np.any(ku < 0):
            raise ValueError("Hydraulic conductivity (ku) must be non-negative")

    # Validate soil type if provided
    if soil is not None:
        # This will be validated in the parameter manager
        if not isinstance(soil, str):
            raise ValueError("Soil type must be a string")

def validate_model_inputs(model, **params):
    """
    Validate model-specific inputs and parameters.

    Parameters:
    -----------
    model : str
        Model type
    **params : dict
        Model parameters

    Raises:
    -------
    ValueError : If model inputs are invalid
    """
    # Validate model exists
    valid_models = [
        'vg', 'kosugi', 'pdi_vg', 'pdi_kosugi', 'pdi_fx',
        'bimodal_vg', 'bimodal_kosugi'
    ]
    if model not in valid_models:
        raise ValueError(f"Unknown model '{model}'. Valid models: {valid_models}")

    # Basic parameter validation
    # Skip non-numeric parameters
    skip_params = {'texture', 'optkc', 'optknc'}  # Parameters that are allowed to be non-numeric

    for param, value in params.items():
        if param in skip_params:
            continue  # Skip validation for non-numeric parameters

        if not isinstance(value, (int, float, np.number)):
            try:
                float(value)
            except (ValueError, TypeError):
                raise ValueError(f"Parameter '{param}' must be numeric, got {type(value)}")

        if np.isnan(value) or np.isinf(value):
            raise ValueError(f"Parameter '{param}' cannot be NaN or infinite")

    # Model-specific validations
    if model == 'vg':
        _validate_vg_params(params)
    elif model == 'kosugi':
        _validate_kosugi_params(params)
    elif model.startswith('pdi'):
        _validate_pdi_params(model, params)
    elif model.startswith('bimodal'):
        _validate_bimodal_params(model, params)

def _validate_vg_params(params):
    """Validate Van Genuchten parameters."""
    if 'n' in params and params['n'] <= 1.0:
        raise ValueError("Van Genuchten n parameter must be > 1.0")

    if 'alpha' in params and params['alpha'] <= 0:
        raise ValueError("Van Genuchten alpha parameter must be positive")

    if 'thr' in params and 'ths' in params:
        if params['thr'] >= params['ths']:
            raise ValueError("thr must be less than ths")

    if 'm' in params and 'n' in params:
        expected_m = 1.0 - 1.0 / params['n']
        if abs(params['m'] - expected_m) > 1e-6:
            raise ValueError(f"m parameter inconsistent with n. Expected {expected_m:.6f}")

def _validate_kosugi_params(params):
    """Validate Kosugi parameters."""
    if 'sigma' in params and params['sigma'] <= 0:
        raise ValueError("Kosugi sigma parameter must be positive")

    if 'hm' in params and params['hm'] <= 0:
        raise ValueError("Kosugi hm parameter must be positive")

    if 'thr' in params and 'ths' in params:
        if params['thr'] >= params['ths']:
            raise ValueError("thr must be less than ths")

def _validate_pdi_params(model, params):
    """Validate PDI model parameters."""
    # First validate base model parameters
    if 'vg' in model:
        _validate_vg_params(params)
    elif 'kosugi' in model:
        _validate_kosugi_params(params)

    # PDI-specific validations
    if 'h0' in params and params['h0'] <= 0:
        raise ValueError("PDI h0 parameter must be positive")

    if 'taus' in params and params['taus'] <= 0:
        raise ValueError("PDI taus parameter must be positive")

    if 'af' in params and params['af'] <= 0:
        raise ValueError("PDI af parameter must be positive")

    if 'hclip' in params and params['hclip'] < 0:
        raise ValueError("PDI hclip parameter must be non-negative")

def _validate_bimodal_params(model, params):
    """Validate bimodal model parameters."""
    # First validate PDI parameters
    _validate_pdi_params(model, params)

    # Bimodal-specific validations
    if 'w2' in params:
        if not 0 < params['w2'] < 1:
            raise ValueError("Bimodal weight w2 must be between 0 and 1")

    if 'w1' in params and 'w2' in params:
        if abs(params['w1'] + params['w2'] - 1.0) > 1e-6:
            raise ValueError("Bimodal weights w1 + w2 must equal 1.0")

    # Check that pore systems are different
    if 'vg' in model:
        if 'alpha1' in params and 'alpha2' in params:
            if abs(params['alpha1'] - params['alpha2']) / max(params['alpha1'], params['alpha2']) < 0.1:
                raise ValueError("Bimodal alpha parameters should be sufficiently different")

    if 'kosugi' in model:
        if 'hm1' in params and 'hm2' in params:
            if abs(params['hm1'] - params['hm2']) / max(params['hm1'], params['hm2']) < 0.1:
                raise ValueError("Bimodal hm parameters should be sufficiently different")

def validate_array_consistency(*arrays, names=None):
    """
    Validate that arrays have consistent shapes and no invalid values.

    Parameters:
    -----------
    *arrays : array_like
        Arrays to validate
    names : list of str, optional
        Names of arrays for error messages

    Raises:
    -------
    ValueError : If arrays are inconsistent
    """
    if not arrays:
        return

    if names is None:
        names = [f"array_{i}" for i in range(len(arrays))]

    # Convert to numpy arrays
    arrays = [np.asarray(arr) for arr in arrays]

    # Check shapes
    shape = arrays[0].shape
    for i, arr in enumerate(arrays[1:], 1):
        if arr.shape != shape:
            raise ValueError(f"Array shape mismatch: {names[0]} has shape {shape}, "
                           f"{names[i]} has shape {arr.shape}")

    # Check for invalid values
    for i, arr in enumerate(arrays):
        if np.any(np.isnan(arr)):
            raise ValueError(f"Array {names[i]} contains NaN values")

        if np.any(np.isinf(arr)):
            raise ValueError(f"Array {names[i]} contains infinite values")

def validate_temperature(temperature):
    """
    Validate temperature input.

    Parameters:
    -----------
    temperature : float
        Temperature in Celsius

    Raises:
    -------
    ValueError : If temperature is invalid
    """
    if not isinstance(temperature, (int, float, np.number)):
        raise ValueError("Temperature must be numeric")

    if np.isnan(temperature) or np.isinf(temperature):
        raise ValueError("Temperature cannot be NaN or infinite")

    if temperature < -50 or temperature > 100:
        raise ValueError("Temperature must be between -50°C and 100°C")

def validate_data_pairs(x_data, y_data, x_name="x", y_name="y"):
    """
    Validate paired data arrays for fitting.

    Parameters:
    -----------
    x_data : array_like
        Independent variable data
    y_data : array_like
        Dependent variable data
    x_name : str
        Name of independent variable
    y_name : str
        Name of dependent variable

    Raises:
    -------
    ValueError : If data is invalid
    """
    x_data = np.asarray(x_data)
    y_data = np.asarray(y_data)

    if x_data.size == 0 or y_data.size == 0:
        raise ValueError("Data arrays cannot be empty")

    if x_data.shape != y_data.shape:
        raise ValueError(f"Data shape mismatch: {x_name} has shape {x_data.shape}, "
                        f"{y_name} has shape {y_data.shape}")

    if x_data.size < 3:
        raise ValueError("At least 3 data points required for fitting")

    # Check for invalid values
    x_valid = np.isfinite(x_data)
    y_valid = np.isfinite(y_data)
    both_valid = x_valid & y_valid

    if not np.any(both_valid):
        raise ValueError("No valid data pairs found")

    if np.sum(both_valid) < 3:
        raise ValueError("At least 3 valid data pairs required for fitting")

def sanitize_array_input(data, name="data", allow_negative=True, min_value=None, max_value=None):
    """
    Sanitize and validate array input.

    Parameters:
    -----------
    data : array_like
        Input data
    name : str
        Name for error messages
    allow_negative : bool
        Whether negative values are allowed
    min_value : float, optional
        Minimum allowed value
    max_value : float, optional
        Maximum allowed value

    Returns:
    --------
    np.ndarray : Sanitized array

    Raises:
    -------
    ValueError : If data is invalid
    """
    data = np.asarray(data, dtype=float)

    # Check for empty array
    if data.size == 0:
        raise ValueError(f"{name} cannot be empty")

    # Check for invalid values
    if np.any(np.isnan(data)):
        raise ValueError(f"{name} contains NaN values")

    if np.any(np.isinf(data)):
        raise ValueError(f"{name} contains infinite values")

    # Check sign constraint
    if not allow_negative and np.any(data < 0):
        raise ValueError(f"{name} cannot contain negative values")

    # Check bounds
    if min_value is not None and np.any(data < min_value):
        raise ValueError(f"{name} values must be >= {min_value}")

    if max_value is not None and np.any(data > max_value):
        raise ValueError(f"{name} values must be <= {max_value}")

    return data