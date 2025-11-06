"""
Parameter constraints and bounds for optimization.

This module defines parameter constraints, bounds, and validation
for different soil hydraulic models during parameter fitting.
"""

import numpy as np
from ..core.parameters import MODEL_PARAMETERS

def get_parameter_constraints(model, fix_params=None, custom_bounds=None):
    """
    Get parameter constraints (bounds) for a given model.

    Parameters:
    -----------
    model : str
        Model type
    fix_params : dict, optional
        Parameters to fix during optimization {param: value}
    custom_bounds : dict, optional
        Custom bounds to override defaults {param: (min, max)}

    Returns:
    --------
    dict : Parameter bounds {param: (min, max)}
    """
    # Base constraints for common parameters
    base_constraints = {
        'thr': (0.0, 0.4),
        'ths': (0.1, 0.7),
        'alpha': (0.001, 10.0),
        'n': (1.01, 10.0),
        'm': (0.01, 0.99),
        'ks': (1e-6, 1e6),
        'l': (0.0, 2.0),
        'hm': (1.0, 1000.0),
        'sigma': (0.1, 5.0),
        'h0': (1e4, 1e7),
        'taus': (0.001, 1.0),
        'tautort': (-2.0, 2.0),
        'hclip': (0.0, 100.0),
        'af': (0.5, 3.0),
        'afx': (0.001, 10.0),
        'nfx': (1.01, 10.0),
        'mfx': (0.01, 0.99),
        'w2': (0.01, 0.99),
        'w1': (0.01, 0.99),
        'alpha1': (0.001, 10.0),
        'alpha2': (0.001, 10.0),
        'n1': (1.01, 10.0),
        'n2': (1.01, 10.0),
        'hm1': (1.0, 1000.0),
        'hm2': (1.0, 1000.0),
        'sigma1': (0.1, 5.0),
        'sigma2': (0.1, 5.0),
        'cfilm': (1e-10, 1e-2)
    }

    # Use single source of truth from core.parameters
    if model not in MODEL_PARAMETERS:
        available = list(MODEL_PARAMETERS.keys())
        raise ValueError(f"Unknown model '{model}'. Available: {available}")

    # Get constraints for this model
    required_params = MODEL_PARAMETERS[model]
    constraints = {}

    for param in required_params:
        if fix_params and param in fix_params:
            # Fixed parameter - use tight bounds around fixed value
            fixed_value = fix_params[param]
            constraints[param] = (fixed_value - 1e-8, fixed_value + 1e-8)
        elif custom_bounds and param in custom_bounds:
            # Use custom bounds if provided
            constraints[param] = custom_bounds[param]
        else:
            constraints[param] = base_constraints.get(param, (0.0, 1.0))

    # Apply model-specific constraint modifications
    constraints = _apply_model_specific_constraints(model, constraints, custom_bounds)

    return constraints

def _apply_model_specific_constraints(model, constraints, custom_bounds=None):
    """Apply model-specific constraint modifications."""
    constraints = constraints.copy()

    # Define default bounds here for use in this function
    default_alpha = (0.001, 10.0)
    default_hm = (1.0, 1000.0)

    # Van Genuchten models - ensure physical relationships
    if 'vg' in model:
        # For VG models, ensure reasonable alpha-n relationships
        if 'alpha' in constraints and 'n' in constraints:
            # Typical relationships for different soil types
            # Sandy soils: high alpha, high n
            # Clay soils: low alpha, low n
            pass

    # Kosugi models
    if 'kosugi' in model:
        # Ensure reasonable hm-sigma relationships
        pass

    # PDI models - additional constraints
    if model.startswith('pdi'):
        # h0 should be much larger than typical psi values
        if 'h0' in constraints and (not custom_bounds or 'h0' not in custom_bounds):
            constraints['h0'] = (1e5, 1e7)

        # taus typically small for PDI
        if 'taus' in constraints and (not custom_bounds or 'taus' not in custom_bounds):
            constraints['taus'] = (0.01, 0.5)

    # Bimodal models - ensure proper weighting
    if model.startswith('bimodal'):
        if 'w2' in constraints and (not custom_bounds or 'w2' not in custom_bounds):
            constraints['w2'] = (0.05, 0.95)  # Avoid extreme weights

        # NOTE: We do NOT enforce alpha1 > alpha2 or alpha2 > alpha1 automatically
        # because there is NO universal convention for bimodal subscript ordering:
        # - Some implementations: 1=matrix (small alpha), 2=macro (large alpha)
        # - Other implementations: 1=macro (large alpha), 2=matrix (small alpha)
        # - Papers (Durner 1994, Peters 2013) don't mandate a specific convention
        #
        # The optimizer should be free to fit either convention. If you need to
        # enforce a specific ordering, use custom_bounds:
        #   custom_bounds={'alpha1': (0.0001, 0.01), 'alpha2': (0.01, 20.0)}  # alpha2 > alpha1
        #   custom_bounds={'alpha1': (0.01, 20.0), 'alpha2': (0.0001, 0.01)}  # alpha1 > alpha2

    return constraints

def validate_parameter_consistency(model, params):
    """
    Validate parameter consistency beyond simple bounds.

    Parameters:
    -----------
    model : str
        Model type
    params : dict
        Parameter values

    Returns:
    --------
    bool : True if parameters are consistent

    Raises:
    -------
    ValueError : If parameters are inconsistent
    """
    # Basic physical consistency checks
    if 'thr' in params and 'ths' in params:
        if params['thr'] >= params['ths']:
            raise ValueError("Residual water content must be less than saturated water content")

    # Van Genuchten specific
    if 'n' in params:
        if params['n'] <= 1.0:
            raise ValueError("Van Genuchten n parameter must be > 1.0")

        # Check if m is consistent with n
        if 'm' in params:
            expected_m = 1.0 - 1.0 / params['n']
            if abs(params['m'] - expected_m) > 1e-6:
                raise ValueError(f"m parameter inconsistent with n. Expected {expected_m}, got {params['m']}")

    # Kosugi specific
    if 'sigma' in params:
        if params['sigma'] <= 0:
            raise ValueError("Kosugi sigma parameter must be positive")

    # Bimodal specific
    if model.startswith('bimodal'):
        if 'w2' in params:
            if not 0 < params['w2'] < 1:
                raise ValueError("Bimodal weight w2 must be between 0 and 1")

        # Check that pore systems are different (but don't enforce ordering)
        if 'alpha1' in params and 'alpha2' in params:
            ratio = max(params['alpha1'], params['alpha2']) / min(params['alpha1'], params['alpha2'])
            if ratio < 1.5:
                # Too similar - might indicate convergence issue
                import warnings
                warnings.warn(
                    f"Bimodal alpha parameters are very similar (alpha1={params['alpha1']:.4f}, "
                    f"alpha2={params['alpha2']:.4f}). This may indicate the model is over-parameterized "
                    f"for your data, or you might need a unimodal model instead."
                )

        if 'hm1' in params and 'hm2' in params:
            ratio = max(params['hm1'], params['hm2']) / min(params['hm1'], params['hm2'])
            if ratio < 1.5:
                import warnings
                warnings.warn(
                    f"Bimodal hm parameters are very similar (hm1={params['hm1']:.4f}, "
                    f"hm2={params['hm2']:.4f}). This may indicate the model is over-parameterized."
                )

    return True

def create_parameter_transformation(constraints):
    """
    Create parameter transformation functions for unconstrained optimization.

    Parameters:
    -----------
    constraints : dict
        Parameter bounds {param: (min, max)}

    Returns:
    --------
    tuple : (transform_to_unconstrained, transform_to_constrained) functions
    """
    def transform_to_unconstrained(params):
        """Transform constrained parameters to unconstrained space."""
        unconstrained = {}
        for param, value in params.items():
            if param in constraints:
                min_val, max_val = constraints[param]
                # Use logit transformation for bounded parameters
                normalized = (value - min_val) / (max_val - min_val)
                normalized = np.clip(normalized, 1e-8, 1 - 1e-8)  # Avoid boundaries
                unconstrained[param] = np.log(normalized / (1 - normalized))
            else:
                unconstrained[param] = value
        return unconstrained

    def transform_to_constrained(unconstrained_params):
        """Transform unconstrained parameters back to constrained space."""
        constrained = {}
        for param, value in unconstrained_params.items():
            if param in constraints:
                min_val, max_val = constraints[param]
                # Inverse logit transformation
                sigmoid = 1 / (1 + np.exp(-value))
                constrained[param] = min_val + sigmoid * (max_val - min_val)
            else:
                constrained[param] = value
        return constrained

    return transform_to_unconstrained, transform_to_constrained

def get_prior_constraints(model, prior_info=None):
    """
    Get prior information constraints for Bayesian-style fitting.

    Parameters:
    -----------
    model : str
        Model type
    prior_info : dict, optional
        Prior information {param: {'mean': value, 'std': value}}

    Returns:
    --------
    dict : Prior constraints
    """
    if prior_info is None:
        return {}

    prior_constraints = {}
    for param, info in prior_info.items():
        if 'mean' in info and 'std' in info:
            # Use 3-sigma bounds
            mean = info['mean']
            std = info['std']
            prior_constraints[param] = (mean - 3*std, mean + 3*std)

    return prior_constraints

def create_penalty_function(constraints, penalty_type='quadratic'):
    """
    Create penalty function for constraint violations.

    Parameters:
    -----------
    constraints : dict
        Parameter bounds
    penalty_type : str
        Type of penalty ('quadratic', 'exponential')

    Returns:
    --------
    callable : Penalty function
    """
    def penalty_function(params):
        """Calculate penalty for constraint violations."""
        penalty = 0.0

        for param, value in params.items():
            if param in constraints:
                min_val, max_val = constraints[param]

                if value < min_val:
                    violation = min_val - value
                elif value > max_val:
                    violation = value - max_val
                else:
                    continue

                if penalty_type == 'quadratic':
                    penalty += violation**2
                elif penalty_type == 'exponential':
                    penalty += np.exp(violation) - 1
                else:
                    penalty += violation

        return penalty

    return penalty_function