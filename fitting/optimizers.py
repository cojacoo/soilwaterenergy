"""
Optimization algorithms for parameter fitting.

This module implements various optimization methods for fitting soil
hydraulic model parameters to observed data.
"""

import numpy as np
from scipy.optimize import minimize, differential_evolution
from scipy.stats import uniform
import warnings

from .objectives import create_objective_function
from .constraints import get_parameter_constraints
from .preprocessing import bin_hydraulic_data
from ..core.parameters import ParameterManager

def fit_parameters(theta_obs=None, psi_obs=None, ku_obs=None, model=None,
                  method='simulated_annealing', initial_params=None,
                  fix_params=None, custom_bounds=None, weights=None,
                  auto_bin=False, n_bins=10, bin_method='mean',
                  weight_method='proportional', **kwargs):
    """
    Fit soil hydraulic model parameters to observed data.

    Parameters:
    -----------
    theta_obs : array_like, optional
        Observed water content data [-]
    psi_obs : array_like, optional
        Observed matric potential data [cm]
    ku_obs : array_like, optional
        Observed hydraulic conductivity data [cm/d]
    model : str
        Model type to fit ('vg', 'kosugi', 'pdi_vg', etc.)
    method : str, default 'simulated_annealing'
        Optimization method:
        - 'simulated_annealing': Simulated annealing (custom implementation)
        - 'differential_evolution': scipy differential evolution
        - 'scipy_minimize': scipy minimize with bounds
    initial_params : dict, optional
        Initial parameter values
    fix_params : dict, optional
        Parameters to fix during optimization
    custom_bounds : dict, optional
        Custom parameter bounds to override defaults {param: (min, max)}
        Example: custom_bounds={'h0': (1e5, 1e6), 'taus': (0.05, 0.15)}
    weights : dict, optional
        Weights for different data types {'theta': 1.0, 'psi': 1.0, 'ku': 1.0}
    auto_bin : bool, default False
        If True, automatically bin data in log(psi) space before fitting to balance
        wet and dry range representation. Recommended when data is heavily biased
        toward wet range (many low psi points, few high psi points).
    n_bins : int, default 10
        Number of bins to use for auto_bin (only used if auto_bin=True)
    bin_method : str, default 'mean'
        Method for aggregating data within bins: 'mean', 'median', or 'geometric_mean'
        (only used if auto_bin=True)
    weight_method : str, default 'proportional'
        Method for computing bin weights: 'proportional' (preserves distribution),
        'equal' (balances wet/dry importance), 'sqrt', or 'inverse'
        (only used if auto_bin=True)
    **kwargs : dict
        Additional optimizer-specific arguments

    Returns:
    --------
    dict : Fitting results containing:
        - 'parameters': fitted parameter values
        - 'objective_value': final objective function value
        - 'r_squared': coefficient of determination
        - 'rmse': root mean square error
        - 'success': optimization success flag
        - 'method': optimization method used
        - 'iterations': number of iterations
        - 'message': optimization message
    """
    if model is None:
        raise ValueError("Model type must be specified")

    # Validate inputs
    data_count = sum(x is not None for x in [theta_obs, psi_obs, ku_obs])
    if data_count == 0:
        raise ValueError("At least one type of observed data must be provided")

    # Apply automatic binning if requested
    if auto_bin:
        if psi_obs is None:
            warnings.warn("auto_bin=True requires psi_obs data. Binning will be skipped.")
        else:
            # Convert to arrays for binning
            psi_obs = np.asarray(psi_obs)
            theta_obs_array = np.asarray(theta_obs) if theta_obs is not None else None
            ku_obs_array = np.asarray(ku_obs) if ku_obs is not None else None

            # Perform binning
            binned = bin_hydraulic_data(
                psi_obs=psi_obs,
                theta_obs=theta_obs_array,
                ku_obs=ku_obs_array,
                n_bins=n_bins,
                bin_method=bin_method,
                return_metadata=True
            )

            # Apply weight method
            from .preprocessing import compute_bin_weights
            bin_weights = compute_bin_weights(binned['weights'], weight_method=weight_method)

            # Update observational data with binned values
            psi_obs = binned['psi']
            if 'theta' in binned:
                theta_obs = binned['theta']
            if 'ku' in binned:
                ku_obs = binned['ku']

            # Update weights
            # Note: If user provided weights dict, we need to handle this carefully
            if weights is None:
                weights = {}

            # Store bin weights (will be combined with user weights in objective function)
            # For now, we use bin weights as point weights
            # The objective function will need to handle this appropriately
            weights['_bin_weights'] = bin_weights

            # Log binning info
            metadata = binned['metadata']
            print(f"Data binned in log(psi) space:")
            print(f"  Original points: {metadata['n_original_points']}")
            print(f"  Binned points: {metadata['n_bins_used']}")
            print(f"  Method: {metadata['bin_method']}")
            print(f"  Weight method: {weight_method}")

    # Prepare data
    obs_data = {}
    pred_vars = {}

    if theta_obs is not None:
        theta_obs = np.asarray(theta_obs)
        if psi_obs is not None:
            psi_obs = np.asarray(psi_obs)
            obs_data['theta'] = theta_obs
            pred_vars['theta'] = psi_obs
        elif ku_obs is not None:
            ku_obs = np.asarray(ku_obs)
            obs_data['theta'] = theta_obs
            pred_vars['theta'] = ku_obs

    if psi_obs is not None and 'theta' not in obs_data:
        psi_obs = np.asarray(psi_obs)
        if theta_obs is not None:
            obs_data['psi'] = psi_obs
            pred_vars['psi'] = theta_obs
        elif ku_obs is not None:
            obs_data['psi'] = psi_obs
            pred_vars['psi'] = ku_obs

    if ku_obs is not None and len(obs_data) == 0:
        ku_obs = np.asarray(ku_obs)
        if theta_obs is not None:
            obs_data['ku'] = ku_obs
            pred_vars['ku'] = theta_obs
        elif psi_obs is not None:
            obs_data['ku'] = ku_obs
            pred_vars['ku'] = psi_obs

    # Handle the case where we have paired observations
    if theta_obs is not None and psi_obs is not None and len(theta_obs) == len(psi_obs):
        obs_data = {'theta': theta_obs}
        pred_vars = {'theta': psi_obs}

    if theta_obs is not None and ku_obs is not None and len(theta_obs) == len(ku_obs):
        if 'theta' not in obs_data:
            obs_data['ku'] = ku_obs
            pred_vars['ku'] = theta_obs

    if psi_obs is not None and ku_obs is not None and len(psi_obs) == len(ku_obs):
        if len(obs_data) == 0:
            obs_data['ku'] = ku_obs
            pred_vars['ku'] = psi_obs

    # Create objective function
    objective_func = create_objective_function(
        obs_data=obs_data,
        pred_vars=pred_vars,
        model=model,
        weights=weights,
        temperature=kwargs.get('temperature', 20.0)
    )

    # Get parameter constraints
    param_manager = ParameterManager()
    constraints = get_parameter_constraints(model, fix_params, custom_bounds)

    # Set up initial parameters
    if initial_params is None:
        initial_params = _get_initial_guess(model, obs_data, pred_vars)

    # Apply fixed parameters
    if fix_params:
        for param, value in fix_params.items():
            initial_params[param] = value

    # Perform optimization
    if method == 'simulated_annealing':
        result = _simulated_annealing(
            objective_func, initial_params, constraints, **kwargs
        )
    elif method == 'differential_evolution':
        result = _differential_evolution(
            objective_func, initial_params, constraints, **kwargs
        )
    elif method == 'scipy_minimize':
        result = _scipy_minimize(
            objective_func, initial_params, constraints, **kwargs
        )
    else:
        available = ['simulated_annealing', 'differential_evolution', 'scipy_minimize']
        raise ValueError(f"Unknown method '{method}'. Available: {available}")

    # Calculate fitting statistics
    fitted_params = result['parameters']
    obj_val = objective_func(fitted_params)

    # Calculate R² and RMSE
    r_squared, rmse = _calculate_fit_statistics(
        obs_data, pred_vars, fitted_params, model,
        temperature=kwargs.get('temperature', 20.0)
    )

    return {
        'parameters': fitted_params,
        'objective_value': obj_val,
        'r_squared': r_squared,
        'rmse': rmse,
        'success': result.get('success', True),
        'method': method,
        'iterations': result.get('iterations', None),
        'message': result.get('message', 'Optimization completed')
    }

def _simulated_annealing(objective_func, initial_params, constraints,
                        max_iter=10000, initial_temp=1000, cooling_rate=0.95,
                        min_temp=1e-6, **kwargs):
    """
    Custom simulated annealing implementation.

    Parameters:
    -----------
    objective_func : callable
        Objective function to minimize
    initial_params : dict
        Initial parameter values
    constraints : dict
        Parameter bounds {param: (min, max)}
    max_iter : int
        Maximum number of iterations
    initial_temp : float
        Initial temperature
    cooling_rate : float
        Temperature cooling rate
    min_temp : float
        Minimum temperature

    Returns:
    --------
    dict : Optimization results
    """
    # Convert to arrays for easier handling
    param_names = list(initial_params.keys())
    current = np.array([initial_params[p] for p in param_names])
    bounds = np.array([constraints[p] for p in param_names])

    best = current.copy()
    current_obj = objective_func({param_names[i]: current[i] for i in range(len(current))})
    best_obj = current_obj

    temp = initial_temp
    iterations = 0

    for iteration in range(max_iter):
        # Generate candidate solution
        candidate = current.copy()

        # Perturb parameters
        for i in range(len(candidate)):
            # Adaptive step size based on temperature
            step_size = (bounds[i, 1] - bounds[i, 0]) * 0.1 * temp / initial_temp
            candidate[i] += np.random.normal(0, step_size)

            # Apply bounds
            candidate[i] = np.clip(candidate[i], bounds[i, 0], bounds[i, 1])

        # Evaluate candidate
        candidate_params = {param_names[i]: candidate[i] for i in range(len(candidate))}

        try:
            candidate_obj = objective_func(candidate_params)
        except:
            candidate_obj = np.inf

        # Accept/reject based on Metropolis criterion
        if candidate_obj < current_obj:
            # Always accept improvement
            current = candidate.copy()
            current_obj = candidate_obj

            if candidate_obj < best_obj:
                best = candidate.copy()
                best_obj = candidate_obj
        else:
            # Accept with probability based on temperature
            delta = candidate_obj - current_obj
            prob = np.exp(-delta / temp) if temp > 0 else 0

            if np.random.random() < prob:
                current = candidate.copy()
                current_obj = candidate_obj

        # Cool down
        temp *= cooling_rate
        temp = max(temp, min_temp)

        iterations += 1

        # Early stopping
        if temp <= min_temp and iteration > max_iter * 0.1:
            break

    best_params = {param_names[i]: best[i] for i in range(len(best))}

    return {
        'parameters': best_params,
        'success': True,
        'iterations': iterations,
        'message': f'SA completed in {iterations} iterations'
    }

def _differential_evolution(objective_func, initial_params, constraints, **kwargs):
    """Wrapper for scipy differential evolution."""
    param_names = list(initial_params.keys())
    bounds = [constraints[p] for p in param_names]

    def obj_wrapper(x):
        params = {param_names[i]: x[i] for i in range(len(x))}
        try:
            return objective_func(params)
        except:
            return np.inf

    # Set default DE parameters
    de_kwargs = {
        'maxiter': kwargs.get('maxiter', 1000),
        'popsize': kwargs.get('popsize', 15),
        'seed': kwargs.get('seed', None),
        'atol': kwargs.get('atol', 1e-6),
        'tol': kwargs.get('tol', 1e-6)
    }

    try:
        result = differential_evolution(obj_wrapper, bounds, **de_kwargs)

        best_params = {param_names[i]: result.x[i] for i in range(len(result.x))}

        return {
            'parameters': best_params,
            'success': result.success,
            'iterations': result.nit,
            'message': result.message
        }
    except Exception as e:
        # Fallback to initial parameters
        return {
            'parameters': initial_params,
            'success': False,
            'iterations': 0,
            'message': f'DE failed: {str(e)}'
        }

def _scipy_minimize(objective_func, initial_params, constraints, **kwargs):
    """Wrapper for scipy minimize with bounds."""
    param_names = list(initial_params.keys())
    x0 = np.array([initial_params[p] for p in param_names])
    bounds = [constraints[p] for p in param_names]

    def obj_wrapper(x):
        params = {param_names[i]: x[i] for i in range(len(x))}
        try:
            return objective_func(params)
        except:
            return np.inf

    # Set default minimization parameters
    min_kwargs = {
        'method': kwargs.get('method', 'L-BFGS-B'),
        'options': {
            'maxiter': kwargs.get('maxiter', 1000),
            'ftol': kwargs.get('ftol', 1e-9)
        }
    }

    try:
        result = minimize(obj_wrapper, x0, bounds=bounds, **min_kwargs)

        best_params = {param_names[i]: result.x[i] for i in range(len(result.x))}

        return {
            'parameters': best_params,
            'success': result.success,
            'iterations': result.nit,
            'message': result.message
        }
    except Exception as e:
        return {
            'parameters': initial_params,
            'success': False,
            'iterations': 0,
            'message': f'Minimize failed: {str(e)}'
        }

def _get_initial_guess(model, obs_data, pred_vars):
    """Generate reasonable initial parameter guess."""
    # This is a simplified initial guess - could be improved
    initial = {}

    if model == 'vg':
        initial = {
            'thr': 0.05,
            'ths': 0.45,
            'alpha': 0.02,
            'n': 1.5,
            'ks': 10.0,
            'l': 0.5
        }
    elif model == 'kosugi':
        initial = {
            'thr': 0.05,
            'ths': 0.45,
            'hm': 50.0,
            'sigma': 1.0,
            'ks': 10.0,
            'l': 0.5
        }
    elif model.startswith('pdi'):
        if 'vg' in model:
            initial = {
                'thr': 0.05,
                'ths': 0.45,
                'alpha': 0.02,
                'n': 1.5,
                'h0': 1e6,
                'taus': 0.062,
                'tautort': 0.5,
                'hclip': 6.0,
                'af': 1.5
            }

    return initial

def _calculate_fit_statistics(obs_data, pred_vars, fitted_params, model, temperature=20.0):
    """Calculate R² and RMSE statistics."""
    from ..core.conversions import SoilHydraulicConverter

    converter = SoilHydraulicConverter()

    total_ss = 0
    residual_ss = 0
    n_points = 0

    for data_type, obs_values in obs_data.items():
        pred_input = pred_vars[data_type]

        # Calculate predictions
        if data_type == 'theta':
            if 'psi' in pred_vars and pred_vars['theta'] is pred_input:
                pred_values = converter.psi_to_theta(pred_input, model, temperature, **fitted_params)
            else:
                pred_values = converter.ku_to_theta(pred_input, model, temperature, **fitted_params)
        elif data_type == 'psi':
            pred_values = converter.theta_to_psi(pred_input, model, temperature, **fitted_params)
        elif data_type == 'ku':
            if 'theta' in pred_vars and pred_vars['ku'] is pred_input:
                pred_values = converter.theta_to_ku(pred_input, model, temperature, **fitted_params)
            else:
                pred_values = converter.psi_to_ku(pred_input, model, temperature, **fitted_params)

        # Remove any NaN or inf values
        valid = np.isfinite(obs_values) & np.isfinite(pred_values)
        obs_clean = obs_values[valid]
        pred_clean = pred_values[valid]

        if len(obs_clean) > 0:
            obs_mean = np.mean(obs_clean)
            total_ss += np.sum((obs_clean - obs_mean)**2)
            residual_ss += np.sum((obs_clean - pred_clean)**2)
            n_points += len(obs_clean)

    # Calculate statistics
    r_squared = 1 - residual_ss / total_ss if total_ss > 0 else 0
    rmse = np.sqrt(residual_ss / n_points) if n_points > 0 else np.inf

    return r_squared, rmse