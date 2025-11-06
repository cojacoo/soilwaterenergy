"""
Objective functions for parameter fitting.

This module provides various objective functions used in parameter
optimization for soil hydraulic models.
"""

import numpy as np
from ..core.conversions import SoilHydraulicConverter

def create_objective_function(obs_data, pred_vars, model, weights=None, temperature=20.0):
    """
    Create an objective function for parameter optimization.

    Parameters:
    -----------
    obs_data : dict
        Observed data {data_type: values}
    pred_vars : dict
        Predictor variables {data_type: input_values}
    model : str
        Model type
    weights : dict, optional
        Weights for different data types
    temperature : float
        Temperature for calculations

    Returns:
    --------
    callable : Objective function that takes parameters dict and returns scalar
    """
    converter = SoilHydraulicConverter()

    # Default weights
    if weights is None:
        weights = {'theta': 1.0, 'psi': 1.0, 'ku': 1.0}

    def objective(params):
        """
        Objective function to minimize.

        Parameters:
        -----------
        params : dict
            Model parameters

        Returns:
        --------
        float : Objective function value (lower is better)
        """
        total_error = 0.0

        try:
            for data_type, obs_values in obs_data.items():
                pred_input = pred_vars[data_type]
                weight = weights.get(data_type, 1.0)

                # Calculate predictions based on data type
                if data_type == 'theta':
                    # Determine input type for theta prediction
                    if isinstance(pred_input, np.ndarray):
                        # Try to determine if pred_input is psi or ku based on magnitude
                        if np.all(pred_input >= 0) and np.max(pred_input) > 100:
                            # Likely psi values (positive, often > 100 cm)
                            pred_values = converter.psi_to_theta(pred_input, model, temperature, **params)
                        else:
                            # Likely ku values
                            pred_values = converter.ku_to_theta(pred_input, model, temperature, **params)
                    else:
                        # Single value - use context to determine type
                        if pred_input > 100:
                            pred_values = converter.psi_to_theta(pred_input, model, temperature, **params)
                        else:
                            pred_values = converter.ku_to_theta(pred_input, model, temperature, **params)

                elif data_type == 'psi':
                    pred_values = converter.theta_to_psi(pred_input, model, temperature, **params)

                elif data_type == 'ku':
                    # Determine input type for ku prediction
                    if isinstance(pred_input, np.ndarray):
                        if np.all(pred_input <= 1.0):
                            # Likely theta values
                            pred_values = converter.theta_to_ku(pred_input, model, temperature, **params)
                        else:
                            # Likely psi values
                            pred_values = converter.psi_to_ku(pred_input, model, temperature, **params)
                    else:
                        if pred_input <= 1.0:
                            pred_values = converter.theta_to_ku(pred_input, model, temperature, **params)
                        else:
                            pred_values = converter.psi_to_ku(pred_input, model, temperature, **params)

                else:
                    raise ValueError(f"Unknown data type: {data_type}")

                # Calculate error
                error = _calculate_error(obs_values, pred_values, data_type)
                total_error += weight * error

        except Exception as e:
            # Return large error if calculation fails
            return 1e10

        return total_error

    return objective

def _calculate_error(observed, predicted, data_type='linear'):
    """
    Calculate error between observed and predicted values.

    Parameters:
    -----------
    observed : array_like
        Observed values
    predicted : array_like
        Predicted values
    data_type : str
        Type of data to determine error calculation method

    Returns:
    --------
    float : Error value
    """
    observed = np.asarray(observed)
    predicted = np.asarray(predicted)

    # Remove any NaN or infinite values
    valid = np.isfinite(observed) & np.isfinite(predicted)
    if not np.any(valid):
        return 1e10

    obs_clean = observed[valid]
    pred_clean = predicted[valid]

    if data_type == 'ku':
        # For hydraulic conductivity, use log-space RMSE due to large range
        obs_log = np.log10(np.maximum(obs_clean, 1e-10))
        pred_log = np.log10(np.maximum(pred_clean, 1e-10))
        error = np.sqrt(np.mean((obs_log - pred_log)**2))
    else:
        # For theta and psi, use regular RMSE
        error = np.sqrt(np.mean((obs_clean - pred_clean)**2))

    return error

def create_multi_objective_function(obs_data_list, pred_vars_list, model_list,
                                  weights=None, temperature=20.0):
    """
    Create objective function for fitting multiple models simultaneously.

    Parameters:
    -----------
    obs_data_list : list of dict
        List of observed data dictionaries
    pred_vars_list : list of dict
        List of predictor variable dictionaries
    model_list : list of str
        List of model types
    weights : dict, optional
        Weights for different objectives
    temperature : float
        Temperature for calculations

    Returns:
    --------
    callable : Multi-objective function
    """
    objectives = []

    for obs_data, pred_vars, model in zip(obs_data_list, pred_vars_list, model_list):
        obj_func = create_objective_function(obs_data, pred_vars, model, weights, temperature)
        objectives.append(obj_func)

    def multi_objective(params):
        """Multi-objective function."""
        total_error = 0.0
        for i, obj_func in enumerate(objectives):
            weight = weights.get(f'model_{i}', 1.0) if weights else 1.0
            total_error += weight * obj_func(params)
        return total_error

    return multi_objective

def create_weighted_objective_function(obs_data, pred_vars, model,
                                     individual_weights=None, data_weights=None,
                                     temperature=20.0):
    """
    Create objective function with individual point weights.

    Parameters:
    -----------
    obs_data : dict
        Observed data {data_type: values}
    pred_vars : dict
        Predictor variables {data_type: input_values}
    model : str
        Model type
    individual_weights : dict, optional
        Individual point weights {data_type: weight_array}
    data_weights : dict, optional
        Overall data type weights
    temperature : float
        Temperature for calculations

    Returns:
    --------
    callable : Weighted objective function
    """
    converter = SoilHydraulicConverter()

    # Default weights
    if data_weights is None:
        data_weights = {'theta': 1.0, 'psi': 1.0, 'ku': 1.0}

    def weighted_objective(params):
        """Weighted objective function."""
        total_error = 0.0

        try:
            for data_type, obs_values in obs_data.items():
                pred_input = pred_vars[data_type]
                data_weight = data_weights.get(data_type, 1.0)

                # Get individual weights for this data type
                if individual_weights and data_type in individual_weights:
                    point_weights = np.asarray(individual_weights[data_type])
                else:
                    point_weights = np.ones_like(obs_values)

                # Calculate predictions
                if data_type == 'theta':
                    pred_values = converter.psi_to_theta(pred_input, model, temperature, **params)
                elif data_type == 'psi':
                    pred_values = converter.theta_to_psi(pred_input, model, temperature, **params)
                elif data_type == 'ku':
                    pred_values = converter.theta_to_ku(pred_input, model, temperature, **params)

                # Calculate weighted error
                observed = np.asarray(obs_values)
                predicted = np.asarray(pred_values)

                # Remove invalid values
                valid = np.isfinite(observed) & np.isfinite(predicted)
                obs_clean = observed[valid]
                pred_clean = predicted[valid]
                weights_clean = point_weights[valid]

                if len(obs_clean) > 0:
                    if data_type == 'ku':
                        # Log-space error for conductivity
                        obs_log = np.log10(np.maximum(obs_clean, 1e-10))
                        pred_log = np.log10(np.maximum(pred_clean, 1e-10))
                        errors = (obs_log - pred_log)**2
                    else:
                        errors = (obs_clean - pred_clean)**2

                    weighted_error = np.sqrt(np.average(errors, weights=weights_clean))
                    total_error += data_weight * weighted_error

        except Exception as e:
            return 1e10

        return total_error

    return weighted_objective

def create_regularized_objective_function(obs_data, pred_vars, model,
                                        regularization_params=None,
                                        regularization_weights=None,
                                        temperature=20.0):
    """
    Create objective function with parameter regularization.

    Parameters:
    -----------
    obs_data : dict
        Observed data
    pred_vars : dict
        Predictor variables
    model : str
        Model type
    regularization_params : dict, optional
        Target values for regularization {param_name: target_value}
    regularization_weights : dict, optional
        Regularization weights {param_name: weight}
    temperature : float
        Temperature for calculations

    Returns:
    --------
    callable : Regularized objective function
    """
    base_objective = create_objective_function(obs_data, pred_vars, model, temperature=temperature)

    if regularization_params is None:
        return base_objective

    def regularized_objective(params):
        """Regularized objective function."""
        base_error = base_objective(params)

        # Add regularization terms
        reg_error = 0.0
        for param_name, target_value in regularization_params.items():
            if param_name in params:
                weight = regularization_weights.get(param_name, 0.1) if regularization_weights else 0.1
                reg_error += weight * (params[param_name] - target_value)**2

        return base_error + reg_error

    return regularized_objective