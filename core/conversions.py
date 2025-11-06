"""
Core conversion engine for soil hydraulic properties.

This module handles all conversions between theta, psi, and ku using
different soil hydraulic models with inline model selection.
"""

import numpy as np
from scipy.optimize import fsolve, minimize_scalar
from .models import get_model_functions
from .results import HydraulicResult
from ..utils.validation import validate_model_inputs

class SoilHydraulicConverter:
    """Main conversion engine for soil hydraulic properties."""

    def __init__(self):
        """Initialize the converter with model function registry."""
        self.models = get_model_functions()

    def theta_to_psi(self, theta, model, temperature, **params):
        """Convert water content to matric potential."""
        validate_model_inputs(model, **params)
        model_funcs = self.models[model]

        # Use inverse retention function if available
        if hasattr(model_funcs, 'psi_from_theta'):
            return model_funcs.psi_from_theta(theta, temperature, **params)

        # Otherwise solve theta(psi) = theta_target
        def objective(psi_log):
            psi = 10**psi_log
            return model_funcs.theta_from_psi(psi, temperature, **params) - theta

        # Handle array inputs
        theta = np.atleast_1d(theta)
        results = np.zeros_like(theta)

        for i, th in enumerate(theta):
            if th <= params.get('thr', 0):
                results[i] = 1e6  # Very dry
            elif th >= params.get('ths', 1):
                results[i] = 0.0  # Saturated
            else:
                # Solve in log space for stability
                try:
                    log_psi = fsolve(lambda x: objective(x).item() if hasattr(objective(x), 'item')
                                   else objective(x), 2.0, full_output=False)[0]
                    results[i] = 10**log_psi
                except:
                    results[i] = np.nan

        return results.item() if results.size == 1 else results

    def psi_to_theta(self, psi, model, temperature, **params):
        """Convert matric potential to water content."""
        validate_model_inputs(model, **params)
        model_funcs = self.models[model]
        result = model_funcs.theta_from_psi(psi, temperature, **params)

        # Extract value for backward compatibility if needed
        if isinstance(result, HydraulicResult):
            return result.value if not params.get('return_components', False) else result
        else:
            return result

    def theta_to_ku(self, theta, model, temperature, **params):
        """Convert water content to hydraulic conductivity."""
        validate_model_inputs(model, **params)
        model_funcs = self.models[model]

        if hasattr(model_funcs, 'ku_from_theta'):
            result = model_funcs.ku_from_theta(theta, temperature, **params)
        else:
            # Convert theta -> psi -> ku
            psi = self.theta_to_psi(theta, model, temperature, **params)
            result = model_funcs.ku_from_psi(psi, temperature, **params)

        # Extract value for backward compatibility if needed
        if isinstance(result, HydraulicResult):
            return result.value if not params.get('return_components', False) else result
        else:
            return result

    def psi_to_ku(self, psi, model, temperature, **params):
        """Convert matric potential to hydraulic conductivity."""
        validate_model_inputs(model, **params)
        model_funcs = self.models[model]
        result = model_funcs.ku_from_psi(psi, temperature, **params)

        # Extract value for backward compatibility if needed
        if isinstance(result, HydraulicResult):
            return result.value if not params.get('return_components', False) else result
        else:
            return result

    def ku_to_theta(self, ku, model, temperature, **params):
        """Convert hydraulic conductivity to water content."""
        validate_model_inputs(model, **params)
        model_funcs = self.models[model]

        # Solve ku(theta) = ku_target
        def objective(theta, k_target):
            try:
                ku_calc = model_funcs.ku_from_theta(theta, temperature, **params)
                # Extract value if HydraulicResult
                if isinstance(ku_calc, HydraulicResult):
                    ku_calc = ku_calc.value
                residual = ku_calc - k_target
                # Check for NaN and return large penalty
                if np.isnan(residual) or np.isinf(residual):
                    return 1e10
                return residual
            except:
                try:
                    # Fallback to theta -> psi -> ku
                    psi = self.theta_to_psi(theta, model, temperature, **params)
                    if isinstance(psi, HydraulicResult):
                        psi = psi.value
                    ku_calc = model_funcs.ku_from_psi(psi, temperature, **params)
                    if isinstance(ku_calc, HydraulicResult):
                        ku_calc = ku_calc.value
                    residual = ku_calc - k_target
                    # Check for NaN and return large penalty
                    if np.isnan(residual) or np.isinf(residual):
                        return 1e10
                    return residual
                except:
                    return 1e10  # Return large penalty on any error

        # Handle array inputs
        ku = np.atleast_1d(ku)
        results = np.zeros_like(ku)

        thr = params.get('thr', 0)
        ths = params.get('ths', 1)

        for i, k in enumerate(ku):
            if k <= 0:
                results[i] = thr
            elif k >= params.get('ks', 1e6):
                results[i] = ths
            else:
                try:
                    # Use bounded optimization with NaN-safe objective
                    res = minimize_scalar(lambda x: objective(x, k)**2,
                                        bounds=(thr + 1e-6, ths - 1e-6),
                                        method='bounded')
                    if res.success and not np.isnan(res.x):
                        results[i] = res.x
                    else:
                        # Fallback: try with fsolve
                        from scipy.optimize import fsolve
                        theta_init = (thr + ths) / 2.0
                        theta_sol = fsolve(lambda x: objective(x, k), theta_init)[0]
                        if thr <= theta_sol <= ths and not np.isnan(theta_sol):
                            results[i] = theta_sol
                        else:
                            results[i] = np.nan
                except:
                    results[i] = np.nan

        return results.item() if results.size == 1 else results

    def ku_to_psi(self, ku, model, temperature, **params):
        """Convert hydraulic conductivity to matric potential."""
        validate_model_inputs(model, **params)
        model_funcs = self.models[model]

        # Solve ku(psi) = ku_target
        def objective(psi_log, k_target):
            try:
                psi = 10**psi_log
                ku_calc = model_funcs.ku_from_psi(psi, temperature, **params)
                # Extract value if HydraulicResult
                if isinstance(ku_calc, HydraulicResult):
                    ku_calc = ku_calc.value
                residual = ku_calc - k_target
                # Check for NaN and return large penalty
                if np.isnan(residual) or np.isinf(residual):
                    return 1e10
                return residual
            except:
                return 1e10  # Return large penalty on any error

        # Handle array inputs
        ku = np.atleast_1d(ku)
        results = np.zeros_like(ku)

        for i, k in enumerate(ku):
            if k <= 0:
                results[i] = 1e6  # Very dry
            elif k >= params.get('ks', 1e6):
                results[i] = 0.0  # Saturated
            else:
                try:
                    log_psi = fsolve(lambda x: objective(x, k), 2.0, full_output=False)[0]
                    psi = 10**log_psi
                    # Validate result
                    if not np.isnan(psi) and not np.isinf(psi) and psi > 0:
                        results[i] = psi
                    else:
                        results[i] = np.nan
                except:
                    results[i] = np.nan

        return results.item() if results.size == 1 else results

    def calculate_all_properties(self, theta=None, psi=None, ku=None, model=None,
                               temperature=20.0, components=True, **params):
        """Calculate all soil hydraulic properties from one input."""
        validate_model_inputs(model, **params)
        model_funcs = self.models[model]

        # For PDI models, we want to get components, so enable component returns
        if components and model.startswith('pdi'):
            params['return_components'] = True

        # Determine input and calculate other variables
        if theta is not None:
            input_var = 'theta'
            psi_result = self.theta_to_psi(theta, model, temperature, **params)
            ku_result = self.psi_to_ku(psi_result if not isinstance(psi_result, HydraulicResult) else psi_result.value,
                                     model, temperature, **params)
            theta_result = theta  # Input value
        elif psi is not None:
            input_var = 'psi'
            theta_result = self.psi_to_theta(psi, model, temperature, **params)
            ku_result = self.psi_to_ku(psi, model, temperature, **params)
            psi_result = psi  # Input value
        elif ku is not None:
            input_var = 'ku'
            theta_result = self.ku_to_theta(ku, model, temperature, **params)
            psi_result = self.theta_to_psi(theta_result if not isinstance(theta_result, HydraulicResult) else theta_result.value,
                                         model, temperature, **params)
            ku_result = ku  # Input value
        else:
            raise ValueError("One of theta, psi, or ku must be provided")

        # Extract values and components
        def extract_value_and_components(result):
            if isinstance(result, HydraulicResult):
                return result.value, result.components if result.has_components() else None
            else:
                return result, None

        theta_val, theta_comp = extract_value_and_components(theta_result)
        psi_val, psi_comp = extract_value_and_components(psi_result)
        ku_val, ku_comp = extract_value_and_components(ku_result)

        result = {
            'theta': theta_val,
            'psi': psi_val,
            'ku': ku_val,
            'input_variable': input_var,
            'model': model,
            'temperature': temperature,
            'parameters': params
        }

        # Add derivatives
        result['capacity'] = self.water_capacity(theta=theta_val, psi=None, model=model,
                                               temperature=temperature, **params)
        result['diffusivity'] = self.diffusivity(theta=theta_val, psi=None, model=model,
                                                temperature=temperature, **params)

        # Add component breakdown for PDI models
        if components and model.startswith('pdi'):
            result['components'] = {
                'theta': theta_comp or {},
                'ku': ku_comp or {},
                'psi': psi_comp or {}
            }

        return result

    def water_capacity(self, theta=None, psi=None, model=None, temperature=20.0, **params):
        """Calculate water capacity (dtheta/dpsi)."""
        validate_model_inputs(model, **params)
        model_funcs = self.models[model]

        if hasattr(model_funcs, 'capacity'):
            if psi is not None:
                return model_funcs.capacity(psi, temperature, **params)
            else:
                psi = self.theta_to_psi(theta, model, temperature, **params)
                return model_funcs.capacity(psi, temperature, **params)

        # Numerical derivative as fallback
        if psi is not None:
            h = 0.01 * psi if psi > 0 else 0.01
        else:
            psi = self.theta_to_psi(theta, model, temperature, **params)
            h = 0.01 * psi if psi > 0 else 0.01

        theta_plus = self.psi_to_theta(psi + h, model, temperature, **params)
        theta_minus = self.psi_to_theta(psi - h, model, temperature, **params)

        return (theta_plus - theta_minus) / (2 * h)

    def diffusivity(self, theta=None, psi=None, model=None, temperature=20.0, **params):
        """Calculate soil water diffusivity (D = K * dpsi/dtheta)."""
        if theta is not None:
            psi = self.theta_to_psi(theta, model, temperature, **params)

        ku = self.psi_to_ku(psi, model, temperature, **params)
        capacity = self.water_capacity(theta=theta, psi=psi, model=model,
                                     temperature=temperature, **params)

        # D = K / C (where C = dtheta/dpsi)
        return np.where(np.abs(capacity) > 1e-16, ku / capacity, 0.0)