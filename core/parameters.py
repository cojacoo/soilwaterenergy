"""
Parameter management for soil hydraulic models.

This module handles parameter validation, conversion, and management
for different soil hydraulic models.
"""

import numpy as np
from ..data.soil_parameters import get_soil_parameters, extend_to_pdi_parameters
from ..units import UnitSystem, convert_parameter_bounds

# Single source of truth for model parameter requirements
# Used by both ParameterManager and fitting constraints
MODEL_PARAMETERS = {
    'vg': ['thr', 'ths', 'alpha', 'n', 'ks', 'l'],
    'kosugi': ['thr', 'ths', 'hm', 'sigma', 'ks', 'l'],
    'pdi_vg': ['thr', 'ths', 'alpha', 'n', 'h0', 'taus', 'tautort', 'hclip', 'af'],
    'pdi_kosugi': ['thr', 'ths', 'hm', 'sigma', 'h0', 'taus', 'tautort', 'hclip', 'af'],
    'pdi_fx': ['thr', 'ths', 'afx', 'nfx', 'mfx', 'h0', 'taus', 'tautort', 'hclip', 'af'],
    'bimodal_vg': ['thr', 'ths', 'alpha1', 'n1', 'alpha2', 'n2', 'w2',
                   'h0', 'taus', 'tautort', 'hclip', 'af'],
    'bimodal_kosugi': ['thr', 'ths', 'hm1', 'sigma1', 'hm2', 'sigma2', 'w2',
                       'h0', 'taus', 'tautort', 'hclip', 'af']
}

class ParameterManager:
    """Manages parameters for different soil hydraulic models."""

    def __init__(self):
        """Initialize parameter manager."""
        # Use the module-level constant as single source of truth
        self.model_requirements = MODEL_PARAMETERS

        # Parameter bounds in hydro units (cm, cm/d, 1/cm)
        self.parameter_bounds_hydro = {
            'thr': (0.0, 0.4),
            'ths': (0.01, 0.7),
            'alpha': (0.00001, 20.0),  # [1/cm] - Extended for coarse textures (sand = 14.5)
            'n': (1.01, 15.0),
            'm': (0.01, 0.99),
            'ks': (1e-7, 1e6),  # [cm/d]
            'l': (0.0, 2.0),
            'hm': (1.0, 1000.0),  # [cm]
            'sigma': (0.1, 5.0),
            'h0': (1e3, 1e8),  # [cm]
            'taus': (0.001, 1.0),
            'tautort': (-2.0, 2.0),
            'hclip': (0.0, 100.0),  # [cm]
            'af': (0.5, 3.0),
            'afx': (0.001, 10.0),  # [1/cm]
            'nfx': (1.01, 10.0),
            'mfx': (0.01, 0.99),
            'w2': (0.01, 0.99),
            'alpha1': (0.0001, 20.0),  # [1/cm] - Extended for coarse textures
            'alpha2': (0.0001, 20.0),  # [1/cm] - Extended for coarse textures
            'n1': (1.01, 15.0),
            'n2': (1.01, 15.0),
            'hm1': (1.0, 1000.0),  # [cm]
            'hm2': (1.0, 1000.0),  # [cm]
            'sigma1': (0.1, 5.0),
            'sigma2': (0.1, 5.0)
        }

        # Convert to SI bounds (hPa, m/s, 1/hPa)
        self.parameter_bounds_SI = convert_parameter_bounds(
            self.parameter_bounds_hydro, to_units='SI'
        )

        # Keep backwards compatibility
        self.parameter_bounds = self.parameter_bounds_hydro

    def get_parameters(self, model, soil=None, **user_params):
        """
        Get complete parameter set for a model.

        Parameters:
        -----------
        model : str
            Model type
        soil : str, optional
            Soil type for database lookup
        **user_params : dict
            User-provided parameters

        Returns:
        --------
        dict : Complete parameter set
        """
        if model not in self.model_requirements:
            available = list(self.model_requirements.keys())
            raise ValueError(f"Unknown model '{model}'. Available: {available}")

        # Start with defaults or soil database
        if soil is not None:
            # Get base parameters from soil database
            base_params = get_soil_parameters(soil)

            # Extend to PDI parameters if needed
            if model.startswith('pdi') or model.startswith('bimodal'):
                base_params = extend_to_pdi_parameters(base_params)

        else:
            base_params = {}

        # Override with user-provided parameters
        params = {**base_params, **user_params}

        # Add derived parameters
        params = self._add_derived_parameters(model, params)

        # Validate required parameters
        required = self.model_requirements[model]
        missing = [p for p in required if p not in params]
        if missing:
            raise ValueError(f"Missing required parameters for {model}: {missing}")

        # Validate parameter bounds
        self.validate_parameters(model, **params)

        return params

    def _add_derived_parameters(self, model, params):
        """Add derived parameters based on model requirements."""
        params = params.copy()

        # Add m parameter for Van Genuchten models
        if 'n' in params and 'm' not in params:
            params['m'] = 1.0 - 1.0 / params['n']

        # Add default l parameter if missing
        if 'l' not in params:
            params['l'] = 0.5

        # Add default ks if missing (will need to be provided by user)
        # This is mainly for parameter validation
        if model in ['vg', 'kosugi'] and 'ks' not in params:
            params['ks'] = 10.0  # Default value

        # Add bimodal derived parameters
        if model.startswith('bimodal') and 'w1' not in params and 'w2' in params:
            params['w1'] = 1.0 - params['w2']

        return params

    def validate_parameters(self, model, units='hydro', **params):
        """
        Validate parameters for physical consistency.

        Parameters:
        -----------
        model : str
            Model type
        units : str, default 'hydro'
            Unit system of parameters: 'hydro' (cm, cm/d, 1/cm) or 'SI' (hPa, m/s, 1/hPa)
        **params : dict
            Parameters to validate

        Raises:
        -------
        ValueError : If parameters are invalid
        """
        # Select appropriate bounds based on unit system
        if units == 'SI':
            bounds_dict = self.parameter_bounds_SI
        else:
            bounds_dict = self.parameter_bounds_hydro

        # Check bounds
        for param, value in params.items():
            if param in bounds_dict:
                bounds = bounds_dict[param]
                if not bounds[0] <= value <= bounds[1]:
                    raise ValueError(
                        f"Parameter {param}={value} outside valid range {bounds} "
                        f"for unit system '{units}'"
                    )

        # Check physical constraints
        if 'thr' in params and 'ths' in params:
            if params['thr'] >= params['ths']:
                raise ValueError("thr must be less than ths")

        if 'n' in params and params['n'] <= 1.0:
            raise ValueError("Van Genuchten n must be > 1.0")

        if 'alpha' in params and params['alpha'] <= 0:
            raise ValueError("alpha must be positive")

        # Model-specific validations for bimodal models
        if model == 'bimodal_vg':
            # Check w2 weight parameter
            if 'w2' in params:
                if not 0 < params['w2'] < 1:
                    raise ValueError(f"w2 must be between 0 and 1, got {params['w2']}")

            # Check n parameters
            if 'n1' in params and params['n1'] <= 1.0:
                raise ValueError("Van Genuchten n1 must be > 1.0")
            if 'n2' in params and params['n2'] <= 1.0:
                raise ValueError("Van Genuchten n2 must be > 1.0")

            # Check alpha parameters
            if 'alpha1' in params and params['alpha1'] <= 0:
                raise ValueError("alpha1 must be positive")
            if 'alpha2' in params and params['alpha2'] <= 0:
                raise ValueError("alpha2 must be positive")

            # Check that pore systems are different (but don't enforce ordering)
            # NOTE: There is NO universal convention for subscript ordering!
            # Some implementations: 1=matrix (small α), 2=macro (large α)
            # Other implementations: 1=macro (large α), 2=matrix (small α)
            # See BIMODAL_CONVENTIONS.md for details
            if 'alpha1' in params and 'alpha2' in params:
                ratio = max(params['alpha1'], params['alpha2']) / min(params['alpha1'], params['alpha2'])
                if ratio < 1.5:
                    import warnings
                    warnings.warn(
                        f"Bimodal alpha parameters are very similar (alpha1={params['alpha1']:.4f}, "
                        f"alpha2={params['alpha2']:.4f}). This may indicate the model is over-parameterized "
                        f"for your data, or you might need a unimodal model instead."
                    )

        if model == 'bimodal_kosugi':
            # Check w2 weight parameter
            if 'w2' in params:
                if not 0 < params['w2'] < 1:
                    raise ValueError(f"w2 must be between 0 and 1, got {params['w2']}")

            # Check sigma parameters
            if 'sigma1' in params and params['sigma1'] <= 0:
                raise ValueError("sigma1 must be positive")
            if 'sigma2' in params and params['sigma2'] <= 0:
                raise ValueError("sigma2 must be positive")

            # Check hm parameters
            if 'hm1' in params and params['hm1'] <= 0:
                raise ValueError("hm1 must be positive")
            if 'hm2' in params and params['hm2'] <= 0:
                raise ValueError("hm2 must be positive")

            # Check that pore systems are different (but don't enforce ordering)
            # NOTE: There is NO universal convention for subscript ordering!
            # See BIMODAL_CONVENTIONS.md for details
            if 'hm1' in params and 'hm2' in params:
                ratio = max(params['hm1'], params['hm2']) / min(params['hm1'], params['hm2'])
                if ratio < 1.5:
                    import warnings
                    warnings.warn(
                        f"Bimodal hm parameters are very similar (hm1={params['hm1']:.4f}, "
                        f"hm2={params['hm2']:.4f}). This may indicate the model is over-parameterized "
                        f"for your data, or you might need a unimodal model instead."
                    )

        return True

    def get_parameter_info(self, parameter, units='hydro'):
        """
        Get information about a parameter.

        Parameters:
        -----------
        parameter : str
            Parameter name
        units : str, default 'hydro'
            Unit system for bounds: 'hydro' or 'SI'

        Returns:
        --------
        dict : Parameter information including bounds and description
        """
        # Descriptions for hydro units
        descriptions_hydro = {
            'thr': 'Residual water content [-]',
            'ths': 'Saturated water content (porosity) [-]',
            'alpha': 'Van Genuchten alpha parameter [1/cm]',
            'n': 'Van Genuchten n parameter [-]',
            'm': 'Van Genuchten m parameter [-], calculated as 1-1/n',
            'ks': 'Saturated hydraulic conductivity [cm/d]',
            'l': 'Tortuosity parameter [-]',
            'hm': 'Kosugi median pressure head [cm]',
            'sigma': 'Kosugi standard deviation [-]',
            'h0': 'PDI transition point [cm]',
            'taus': 'PDI tortuosity factor [-]',
            'tautort': 'PDI tortuosity exponent [-]',
            'hclip': 'PDI numerical clipping parameter [cm]',
            'af': 'PDI film flow exponent [-]',
            'w2': 'Weight of second pore system in bimodal models [-]',
            # Bimodal Van Genuchten parameters (no assumed convention for subscripts)
            'alpha1': 'Van Genuchten alpha for first pore system [1/cm]',
            'alpha2': 'Van Genuchten alpha for second pore system [1/cm]',
            'n1': 'Van Genuchten n for first pore system [-]',
            'n2': 'Van Genuchten n for second pore system [-]',
            'm1': 'Van Genuchten m for first pore system [-]',
            'm2': 'Van Genuchten m for second pore system [-]',
            # Bimodal Kosugi parameters (no assumed convention for subscripts)
            'hm1': 'Kosugi median pressure head for first pore system [cm]',
            'hm2': 'Kosugi median pressure head for second pore system [cm]',
            'sigma1': 'Kosugi standard deviation for first pore system [-]',
            'sigma2': 'Kosugi standard deviation for second pore system [-]',
            # Fredlund-Xing parameters
            'afx': 'Fredlund-Xing alpha parameter [1/cm]',
            'nfx': 'Fredlund-Xing n parameter [-]',
            'mfx': 'Fredlund-Xing m parameter [-]'
        }

        # Descriptions for SI units (update units where needed)
        descriptions_SI = {
            'thr': 'Residual water content [-]',
            'ths': 'Saturated water content (porosity) [-]',
            'alpha': 'Van Genuchten alpha parameter [1/hPa]',
            'n': 'Van Genuchten n parameter [-]',
            'm': 'Van Genuchten m parameter [-], calculated as 1-1/n',
            'ks': 'Saturated hydraulic conductivity [m/s]',
            'l': 'Tortuosity parameter [-]',
            'hm': 'Kosugi median pressure head [hPa]',
            'sigma': 'Kosugi standard deviation [-]',
            'h0': 'PDI transition point [hPa]',
            'taus': 'PDI tortuosity factor [-]',
            'tautort': 'PDI tortuosity exponent [-]',
            'hclip': 'PDI numerical clipping parameter [hPa]',
            'af': 'PDI film flow exponent [-]',
            'w2': 'Weight of second pore system in bimodal models [-]',
            # Bimodal Van Genuchten parameters (no assumed convention for subscripts)
            'alpha1': 'Van Genuchten alpha for first pore system [1/hPa]',
            'alpha2': 'Van Genuchten alpha for second pore system [1/hPa]',
            'n1': 'Van Genuchten n for first pore system [-]',
            'n2': 'Van Genuchten n for second pore system [-]',
            'm1': 'Van Genuchten m for first pore system [-]',
            'm2': 'Van Genuchten m for second pore system [-]',
            # Bimodal Kosugi parameters (no assumed convention for subscripts)
            'hm1': 'Kosugi median pressure head for first pore system [hPa]',
            'hm2': 'Kosugi median pressure head for second pore system [hPa]',
            'sigma1': 'Kosugi standard deviation for first pore system [-]',
            'sigma2': 'Kosugi standard deviation for second pore system [-]',
            # Fredlund-Xing parameters
            'afx': 'Fredlund-Xing alpha parameter [1/hPa]',
            'nfx': 'Fredlund-Xing n parameter [-]',
            'mfx': 'Fredlund-Xing m parameter [-]'
        }

        # Select descriptions and bounds based on unit system
        if units == 'SI':
            descriptions = descriptions_SI
            bounds_dict = self.parameter_bounds_SI
        else:
            descriptions = descriptions_hydro
            bounds_dict = self.parameter_bounds_hydro

        return {
            'name': parameter,
            'description': descriptions.get(parameter, 'Unknown parameter'),
            'bounds': bounds_dict.get(parameter, (None, None)),
            'units': units
        }

    def list_model_parameters(self, model):
        """List all required parameters for a model."""
        if model not in self.model_requirements:
            available = list(self.model_requirements.keys())
            raise ValueError(f"Unknown model '{model}'. Available: {available}")

        return self.model_requirements[model]