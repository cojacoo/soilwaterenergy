"""
SoilHydro - Comprehensive Python package for soil hydraulic modeling

Usage-focused interface for soil hydraulic property conversions supporting:
- Multiple models: Van Genuchten, Kosugi, PDI variants, bimodal versions
- Direct conversions: theta <-> psi <-> ku
- Component breakdown: capillary, film, vapor transport
- Temperature effects and parameter databases
- Inverse parameter fitting capabilities

Examples:
    >>> import soilhydro as sh
    >>> psi = sh.theta_to_psi(theta=0.25, model='vg', soil='loam')
    >>> ku = sh.theta_to_ku(theta=0.25, model='pdi_vg', soil='sandy_clay')
    >>> result = sh.calculate_properties(theta=0.25, model='pdi_vg', soil='loam')
    >>> params = sh.fit_parameters(theta_obs, psi_obs, ku_obs, model='vg')

Authors: Based on work by Peters, Durner, Iden, and Carsel & Parrish
"""

import numpy as np
from .core.conversions import SoilHydraulicConverter
from .core.parameters import ParameterManager
from .data import get_soil_parameters, list_soil_types
from .fitting import fit_parameters as _fit_parameters
from .utils.validation import validate_inputs
from .units import UnitConverter, get_unit_labels
from .physical.properties import (
    water_viscosity, water_density, surface_tension,
    vapor_conductivity, film_conductivity_factor,
    beta_factor, kelvin_equation_factor,
    get_physical_constants
)

# Import energy module
from .energy import (
    calculate_energy,
    calculate_energy_curve,
    find_equilibrium,
    calculate_binding_energy,
    energy_from_timeseries,
    EnergyComponents,
    EquilibriumPoint,
    RHO_G_DEFAULT,
    plot_energy_curve,
    plot_energy_components,
    plot_multilayer_energy,
    plot_timeseries_energy,
    plot_energy_vs_observations,
    plot_binding_energy
)

__version__ = "1.0.0"
__author__ = "SoilEnergy Team"

# Initialize global converter and parameter manager
_converter = SoilHydraulicConverter()
_param_manager = ParameterManager()
_unit_converter = UnitConverter()


# ============================================================================
# Generic Wrapper Factory for Conversion Functions
# ============================================================================

def _create_conversion_wrapper(internal_method, input_var, output_var):
    """
    Create a standardized wrapper for conversion functions.

    This eliminates repetitive code by providing a generic pattern for:
    - Input normalization (theta percentage handling)
    - Validation
    - Parameter retrieval from database
    - Unit conversions (input/output)
    - Calling internal converter

    Parameters:
    -----------
    internal_method : callable
        The internal converter method (e.g., _converter.theta_to_psi)
    input_var : str
        Name of input variable: 'theta', 'psi', or 'ku'
    output_var : str
        Name of output variable: 'theta', 'psi', or 'ku'

    Returns:
    --------
    callable : Wrapper function with standardized behavior
    """
    def wrapper(value, model, soil=None, temperature=20.0, units='hydro', **params):
        # Normalize theta input (handle percentage)
        if input_var == 'theta':
            value = _unit_converter.normalize_theta(value, units=units)

        # Validate inputs
        validate_inputs(**{input_var: value}, model=model, soil=soil)

        # Get parameters from database or user input
        parameters = _param_manager.get_parameters(model, soil, **params)

        # Convert parameters and input to internal (hydro) units
        if units == 'SI':
            parameters = _unit_converter.params_to_hydro(parameters, units='SI')
            if input_var != 'theta':
                value = _unit_converter.output_from_SI(value, input_var)

        # Call internal converter (always uses hydro units)
        result = internal_method(value, model, temperature, **parameters)

        # Convert output to SI if requested
        if units == 'SI' and output_var != 'theta':
            result = _unit_converter.output_to_SI(result, output_var)

        return result

    return wrapper


# Primary conversion functions
# Create wrappers for basic conversions using the generic factory
theta_to_psi = _create_conversion_wrapper(_converter.theta_to_psi, 'theta', 'psi')
psi_to_theta = _create_conversion_wrapper(_converter.psi_to_theta, 'psi', 'theta')
theta_to_ku = _create_conversion_wrapper(_converter.theta_to_ku, 'theta', 'ku')
psi_to_ku = _create_conversion_wrapper(_converter.psi_to_ku, 'psi', 'ku')
ku_to_theta = _create_conversion_wrapper(_converter.ku_to_theta, 'ku', 'theta')
ku_to_psi = _create_conversion_wrapper(_converter.ku_to_psi, 'ku', 'psi')

# Add docstrings to wrapped functions
theta_to_psi.__doc__ = """
Convert water content (theta) to matric potential (psi).

Parameters:
-----------
theta : float or array_like
    Volumetric water content [-] or [%].
    If theta > 2, automatically interpreted as percentage.
model : str
    Model type: 'vg', 'kosugi', 'pdi_vg', 'pdi_kosugi', 'pdi_fx',
               'bimodal_vg', 'bimodal_kosugi'
soil : str, optional
    Soil type from database (e.g., 'loam', 'sandy_clay')
temperature : float, default 20.0
    Temperature [°C]
units : str, default 'hydro'
    Unit system for output: 'hydro' (cm) or 'SI' (hPa).
**params : dict
    Model parameters (thr, ths, alpha, n, etc.)

Returns:
--------
psi : float or array_like
    Matric potential [cm] if units='hydro', [hPa] if units='SI'

Examples:
---------
>>> psi = theta_to_psi(0.25, model='vg', soil='loam')
>>> psi = theta_to_psi(25, model='vg', soil='loam')  # Percentage input
"""

psi_to_theta.__doc__ = """
Convert matric potential (psi) to water content (theta).

Parameters:
-----------
psi : float or array_like
    Matric potential [cm] if units='hydro', [hPa] if units='SI'
model : str
    Model type: 'vg', 'kosugi', 'pdi_vg', 'pdi_kosugi', 'pdi_fx',
               'bimodal_vg', 'bimodal_kosugi'
soil : str, optional
    Soil type from database (e.g., 'loam', 'sandy_clay')
temperature : float, default 20.0
    Temperature [°C]
units : str, default 'hydro'
    Unit system for input: 'hydro' (cm) or 'SI' (hPa).
**params : dict
    Model parameters (thr, ths, alpha, n, etc.)

Returns:
--------
theta : float or array_like
    Volumetric water content [-] (dimensionless)

Examples:
---------
>>> theta = psi_to_theta(100, model='vg', soil='loam')
>>> theta = psi_to_theta(98.0665, model='vg', soil='loam', units='SI')
"""

theta_to_ku.__doc__ = """
Convert water content (theta) to unsaturated hydraulic conductivity (ku).

Parameters:
-----------
theta : float or array_like
    Volumetric water content [-] or [%].
    If theta > 2, automatically interpreted as percentage.
model : str
    Model type: 'vg', 'kosugi', 'pdi_vg', 'pdi_kosugi', 'pdi_fx',
               'bimodal_vg', 'bimodal_kosugi'
soil : str, optional
    Soil type from database (e.g., 'loam', 'sandy_clay')
temperature : float, default 20.0
    Temperature [°C]
units : str, default 'hydro'
    Unit system for output: 'hydro' (cm/d) or 'SI' (m/s).
**params : dict
    Model parameters (thr, ths, alpha, n, ks, etc.)

Returns:
--------
ku : float or array_like
    Unsaturated hydraulic conductivity [cm/d] if units='hydro', [m/s] if units='SI'

Examples:
---------
>>> ku = theta_to_ku(0.25, model='vg', soil='loam')
>>> ku = theta_to_ku(25, model='vg', soil='loam', units='SI')  # Percentage, SI output
"""

psi_to_ku.__doc__ = """
Convert matric potential (psi) to unsaturated hydraulic conductivity (ku).

Parameters:
-----------
psi : float or array_like
    Matric potential [cm] if units='hydro', [hPa] if units='SI'
model : str
    Model type: 'vg', 'kosugi', 'pdi_vg', 'pdi_kosugi', 'pdi_fx',
               'bimodal_vg', 'bimodal_kosugi'
soil : str, optional
    Soil type from database (e.g., 'loam', 'sandy_clay')
temperature : float, default 20.0
    Temperature [°C]
units : str, default 'hydro'
    Unit system for input/output: 'hydro' (cm, cm/d) or 'SI' (hPa, m/s).
**params : dict
    Model parameters (thr, ths, alpha, n, ks, etc.)

Returns:
--------
ku : float or array_like
    Unsaturated hydraulic conductivity [cm/d] if units='hydro', [m/s] if units='SI'

Examples:
---------
>>> ku = psi_to_ku(100, model='vg', soil='loam')
>>> ku = psi_to_ku(98.0665, model='vg', soil='loam', units='SI')
"""

ku_to_theta.__doc__ = """
Convert unsaturated hydraulic conductivity (ku) to water content (theta).

Parameters:
-----------
ku : float or array_like
    Unsaturated hydraulic conductivity [cm/d] if units='hydro', [m/s] if units='SI'
model : str
    Model type: 'vg', 'kosugi', 'pdi_vg', 'pdi_kosugi', 'pdi_fx',
               'bimodal_vg', 'bimodal_kosugi'
soil : str, optional
    Soil type from database (e.g., 'loam', 'sandy_clay')
temperature : float, default 20.0
    Temperature [°C]
units : str, default 'hydro'
    Unit system for input: 'hydro' (cm/d) or 'SI' (m/s).
**params : dict
    Model parameters (thr, ths, alpha, n, ks, etc.)

Returns:
--------
theta : float or array_like
    Volumetric water content [-] (dimensionless)

Examples:
---------
>>> theta = ku_to_theta(10.0, model='vg', soil='loam')
>>> theta = ku_to_theta(1.16e-6, model='vg', soil='loam', units='SI')
"""

ku_to_psi.__doc__ = """
Convert unsaturated hydraulic conductivity (ku) to matric potential (psi).

Parameters:
-----------
ku : float or array_like
    Unsaturated hydraulic conductivity [cm/d] if units='hydro', [m/s] if units='SI'
model : str
    Model type: 'vg', 'kosugi', 'pdi_vg', 'pdi_kosugi', 'pdi_fx',
               'bimodal_vg', 'bimodal_kosugi'
soil : str, optional
    Soil type from database (e.g., 'loam', 'sandy_clay')
temperature : float, default 20.0
    Temperature [°C]
units : str, default 'hydro'
    Unit system for input/output: 'hydro' (cm/d, cm) or 'SI' (m/s, hPa).
**params : dict
    Model parameters (thr, ths, alpha, n, ks, etc.)

Returns:
--------
psi : float or array_like
    Matric potential [cm] if units='hydro', [hPa] if units='SI'

Examples:
---------
>>> psi = ku_to_psi(10.0, model='vg', soil='loam')
>>> psi = ku_to_psi(1.16e-6, model='vg', soil='loam', units='SI')
"""

# Combined calculation functions
def calculate_properties(theta=None, psi=None, ku=None, model=None, soil=None,
                        temperature=20.0, components=True, units='hydro', **params):
    """
    Calculate all soil hydraulic properties from one input variable.

    Parameters:
    -----------
    theta : float or array_like, optional
        Volumetric water content [-] or [%].
        If theta > 2, automatically interpreted as percentage.
    psi : float or array_like, optional
        Matric potential [cm] if units='hydro', [hPa] if units='SI'
    ku : float or array_like, optional
        Unsaturated hydraulic conductivity [cm/d] if units='hydro', [m/s] if units='SI'
    model : str
        Model type
    soil : str, optional
        Soil type from database
    temperature : float, default 20.0
        Temperature [°C]
    components : bool, default True
        Return component breakdown for PDI models
    units : str, default 'hydro'
        Unit system for input/output: 'hydro' (cm, cm/d) or 'SI' (hPa, m/s)
    **params : dict
        Model parameters in specified unit system

    Returns:
    --------
    dict : Dictionary with all properties and components
        Keys: 'theta', 'psi', 'ku', 'components' (if requested)
        Units: hydro (cm, cm/d) or SI (hPa, m/s) based on 'units' parameter
    """
    # Validate that exactly one input is provided
    inputs = [x for x in [theta, psi, ku] if x is not None]
    if len(inputs) != 1:
        raise ValueError("Exactly one of theta, psi, or ku must be provided")

    # Handle theta percentage input
    if theta is not None:
        theta = _unit_converter.normalize_theta(theta, units=units)

    validate_inputs(theta=theta, psi=psi, ku=ku, model=model, soil=soil)

    # Get parameters and convert to hydro if needed
    parameters = _param_manager.get_parameters(model, soil, **params)
    if units == 'SI':
        parameters = _unit_converter.params_to_hydro(parameters, units='SI')
        # Convert inputs from SI to hydro
        if psi is not None:
            psi = _unit_converter.output_from_SI(psi, 'psi')
        if ku is not None:
            ku = _unit_converter.output_from_SI(ku, 'ku')

    # Call internal converter (always uses hydro units)
    result = _converter.calculate_all_properties(
        theta=theta, psi=psi, ku=ku, model=model,
        temperature=temperature, components=components, **parameters
    )

    # Convert outputs to SI if requested
    if units == 'SI':
        if 'psi' in result:
            result['psi'] = _unit_converter.output_to_SI(result['psi'], 'psi')
        if 'ku' in result:
            result['ku'] = _unit_converter.output_to_SI(result['ku'], 'ku')
        # Convert component conductivities if present
        if 'components' in result and 'ku' in result['components']:
            for comp_key in result['components']['ku']:
                result['components']['ku'][comp_key] = _unit_converter.output_to_SI(
                    result['components']['ku'][comp_key], 'ku'
                )

    return result

def get_components(theta=None, psi=None, ku=None, model=None, soil=None,
                  temperature=20.0, units='hydro', **params):
    """
    Get component breakdown for PDI models.

    Parameters:
    -----------
    theta : float or array_like, optional
        Volumetric water content [-] or [%]
    psi : float or array_like, optional
        Matric potential [cm] if units='hydro', [hPa] if units='SI'
    ku : float or array_like, optional
        Unsaturated hydraulic conductivity [cm/d] if units='hydro', [m/s] if units='SI'
    model : str
        Model type (must be a PDI model)
    soil : str, optional
        Soil type from database
    temperature : float, default 20.0
        Temperature [°C]
    units : str, default 'hydro'
        Unit system for input/output: 'hydro' (cm, cm/d) or 'SI' (hPa, m/s)
    **params : dict
        Model parameters in specified unit system

    Returns:
    --------
    dict : Component breakdown with 'theta', 'ku', 'psi' keys, each containing
           component dictionaries with 'capillary', 'film', 'vapor' keys
           Units: hydro (cm, cm/d) or SI (hPa, m/s) based on 'units' parameter

    Examples:
    ---------
    >>> # Hydro units
    >>> components = get_components(theta=0.25, model='pdi_vg', soil='loam')
    >>> print(f"Capillary K: {components['ku']['capillary']:.3f} cm/d")
    >>> print(f"Film K: {components['ku']['film']:.3f} cm/d")
    >>> print(f"Vapor K: {components['ku']['vapor']:.3f} cm/d")

    >>> # SI units
    >>> components = get_components(theta=0.25, model='pdi_vg', soil='loam', units='SI')
    >>> print(f"Capillary K: {components['ku']['capillary']:.3e} m/s")
    """
    if not model.startswith('pdi') and not model.startswith('bimodal'):
        raise ValueError(f"Component breakdown only available for PDI models, got '{model}'")

    result = calculate_properties(theta=theta, psi=psi, ku=ku, model=model,
                                soil=soil, temperature=temperature,
                                components=True, units=units, **params)

    return result.get('components', {})

def water_capacity(theta=None, psi=None, model=None, soil=None, temperature=20.0, units='hydro', **params):
    """
    Calculate water capacity (dtheta/dpsi).

    Parameters:
    -----------
    theta : float or array_like, optional
        Volumetric water content [-] or [%].
        If theta > 2, automatically interpreted as percentage.
    psi : float or array_like, optional
        Matric potential [cm] if units='hydro', [hPa] if units='SI'
    model : str
        Model type
    soil : str, optional
        Soil type from database
    temperature : float, default 20.0
        Temperature [°C]
    units : str, default 'hydro'
        Unit system for input/output: 'hydro' (cm, 1/cm) or 'SI' (hPa, 1/hPa).
        If 'SI', parameters should also be in SI units.
    **params : dict
        Model parameters. Units depend on 'units' parameter:
        - 'hydro': alpha [1/cm], ks [cm/d], hm [cm]
        - 'SI': alpha [1/hPa], ks [m/s], hm [hPa]

    Returns:
    --------
    capacity : float or array_like
        Water capacity [1/cm] if units='hydro', [1/hPa] if units='SI'
    """
    if theta is None and psi is None:
        raise ValueError("Either theta or psi must be provided")

    # Normalize theta if provided
    if theta is not None:
        theta = _unit_converter.normalize_theta(theta, units=units)

    validate_inputs(theta=theta, psi=psi, model=model, soil=soil)

    # Get parameters and convert to hydro if needed
    parameters = _param_manager.get_parameters(model, soil, **params)
    if units == 'SI':
        parameters = _unit_converter.params_to_hydro(parameters, units='SI')
        # Convert psi input from SI to hydro if provided
        if psi is not None:
            psi = _unit_converter.output_from_SI(psi, 'psi')

    # Call internal converter (always uses hydro units)
    capacity_hydro = _converter.water_capacity(theta=theta, psi=psi, model=model,
                                              temperature=temperature, **parameters)

    # Convert output to SI if requested
    # Water capacity has units [1/cm] or [1/hPa], same conversion as alpha
    if units == 'SI':
        return capacity_hydro * UnitSystem.CM_TO_HPA
    return capacity_hydro

def diffusivity(theta=None, psi=None, model=None, soil=None, temperature=20.0, units='hydro', **params):
    """
    Calculate soil water diffusivity (D = K * dpsi/dtheta).

    Parameters:
    -----------
    theta : float or array_like, optional
        Volumetric water content [-] or [%].
        If theta > 2, automatically interpreted as percentage.
    psi : float or array_like, optional
        Matric potential [cm] if units='hydro', [hPa] if units='SI'
    model : str
        Model type
    soil : str, optional
        Soil type from database
    temperature : float, default 20.0
        Temperature [°C]
    units : str, default 'hydro'
        Unit system for input/output: 'hydro' (cm, cm²/d) or 'SI' (hPa, m²/s).
        If 'SI', parameters should also be in SI units.
    **params : dict
        Model parameters. Units depend on 'units' parameter:
        - 'hydro': alpha [1/cm], ks [cm/d], hm [cm]
        - 'SI': alpha [1/hPa], ks [m/s], hm [hPa]

    Returns:
    --------
    diffusivity : float or array_like
        Soil water diffusivity [cm²/d] if units='hydro', [m²/s] if units='SI'
    """
    if theta is None and psi is None:
        raise ValueError("Either theta or psi must be provided")

    # Normalize theta if provided
    if theta is not None:
        theta = _unit_converter.normalize_theta(theta, units=units)

    validate_inputs(theta=theta, psi=psi, model=model, soil=soil)

    # Get parameters and convert to hydro if needed
    parameters = _param_manager.get_parameters(model, soil, **params)
    if units == 'SI':
        parameters = _unit_converter.params_to_hydro(parameters, units='SI')
        # Convert psi input from SI to hydro if provided
        if psi is not None:
            psi = _unit_converter.output_from_SI(psi, 'psi')

    # Call internal converter (always uses hydro units)
    diffusivity_hydro = _converter.diffusivity(theta=theta, psi=psi, model=model,
                                              temperature=temperature, **parameters)

    # Convert output to SI if requested
    # Diffusivity: [cm²/d] → [m²/s]
    # Conversion: 1 cm²/d = (0.01 m)² / (86400 s) = 1.157407407e-9 m²/s
    if units == 'SI':
        return diffusivity_hydro * UnitSystem.CMD_TO_MS * UnitSystem.CM_TO_M
    return diffusivity_hydro

def fit_parameters(theta_obs=None, psi_obs=None, ku_obs=None, model=None,
                  method='simulated_annealing', **kwargs):
    """
    Fit model parameters to observed data.

    Parameters:
    -----------
    theta_obs : array_like, optional
        Observed water content data [-]
    psi_obs : array_like, optional
        Observed matric potential data [cm]
    ku_obs : array_like, optional
        Observed hydraulic conductivity data [cm/d]
    model : str
        Model type to fit
    method : str, default 'simulated_annealing'
        Optimization method: 'simulated_annealing', 'differential_evolution',
                            'scipy_minimize'
    **kwargs : dict
        Additional arguments for optimizer

    Returns:
    --------
    dict : Fitted parameters and fitting statistics
    """
    return _fit_parameters(theta_obs=theta_obs, psi_obs=psi_obs, ku_obs=ku_obs,
                          model=model, method=method, **kwargs)

# Utility functions
def list_models():
    """List all available soil hydraulic models."""
    return [
        'vg',              # Standard Van Genuchten
        'kosugi',          # Standard Kosugi
        'pdi_vg',          # PDI Van Genuchten
        'pdi_kosugi',      # PDI Kosugi
        'pdi_fx',          # PDI Fredlund-Xing
        'bimodal_vg',      # Bimodal Van Genuchten
        'bimodal_kosugi'   # Bimodal Kosugi
    ]

def validate_parameters(model, **params):
    """
    Validate parameters for a given model.

    Parameters:
    -----------
    model : str
        Model type
    **params : dict
        Parameters to validate

    Returns:
    --------
    bool : True if parameters are valid

    Raises:
    -------
    ValueError : If parameters are invalid
    """
    return _param_manager.validate_parameters(model, **params)

# Re-export key functions from submodules
from .data import (
    get_soil_parameters,
    list_soil_types,
    create_bimodal_vg_parameters,
    create_bimodal_kosugi_parameters,
    get_example_bimodal_parameters
)

from .fitting.preprocessing import (
    bin_hydraulic_data,
    analyze_data_distribution,
    compute_bin_weights
)

__all__ = [
    # Core conversions
    'theta_to_psi', 'psi_to_theta', 'theta_to_ku', 'psi_to_ku',
    'ku_to_theta', 'ku_to_psi', 'calculate_properties', 'get_components',
    'water_capacity', 'diffusivity',
    # Fitting and parameters
    'fit_parameters', 'validate_parameters',
    # Database and models
    'list_models', 'list_soil_types', 'get_soil_parameters',
    # Bimodal helpers
    'create_bimodal_vg_parameters', 'create_bimodal_kosugi_parameters',
    'get_example_bimodal_parameters',
    # Data binning utilities
    'bin_hydraulic_data', 'analyze_data_distribution', 'compute_bin_weights',
    # Physical properties
    'water_viscosity', 'water_density', 'surface_tension',
    'vapor_conductivity', 'film_conductivity_factor',
    'beta_factor', 'kelvin_equation_factor', 'get_physical_constants',
    # Energy calculations
    'calculate_energy', 'calculate_energy_curve', 'find_equilibrium',
    'calculate_binding_energy', 'energy_from_timeseries',
    'EnergyComponents', 'EquilibriumPoint', 'RHO_G_DEFAULT',
    # Energy visualization
    'plot_energy_curve', 'plot_energy_components', 'plot_multilayer_energy',
    'plot_timeseries_energy', 'plot_energy_vs_observations', 'plot_binding_energy'
]