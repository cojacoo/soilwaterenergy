"""
Temperature-dependent physical properties for soil hydraulic modeling.

This module contains functions for calculating temperature-dependent
physical properties of water and soil-water interactions.
"""

import numpy as np

def water_viscosity(temperature):
    """
    Calculate water viscosity as function of temperature.

    Parameters:
    -----------
    temperature : float or array_like
        Temperature [°C]

    Returns:
    --------
    viscosity : float or array_like
        Water viscosity [kg/(s·m)]
    """
    TC = np.atleast_1d(temperature)
    v1 = 0.00178
    v2 = 0.03370
    v3 = 0.00022
    viscosity = v1 / (1.0 + v2 * TC + v3 * TC**2.0)
    return viscosity.item() if viscosity.size == 1 else viscosity

def water_density(temperature):
    """
    Calculate water density as function of temperature.

    Parameters:
    -----------
    temperature : float or array_like
        Temperature [°C]

    Returns:
    --------
    density : float or array_like
        Water density [kg/m³]
    """
    TC = np.atleast_1d(temperature)
    a0 = 999.83952
    a1 = 16.952577
    a2 = -7.9905127e-3
    a3 = -4.6241757e-5
    a4 = 1.0584601e-7
    a5 = -2.8103006e-10
    b = 0.0168872

    density = (a0 + a1*TC + a2*TC**2.0 + a3*TC**3.0 + a4*TC**4.0 + a5*TC**5.0) / (1 + b*TC)
    return density.item() if density.size == 1 else density

def surface_tension(temperature):
    """
    Calculate surface tension of water-air interface as function of temperature.

    Parameters:
    -----------
    temperature : float or array_like
        Temperature [°C]

    Returns:
    --------
    tension : float or array_like
        Surface tension [N/m]
    """
    TC = np.atleast_1d(temperature)
    tension = 0.001 * (75.6 - 0.1425 * TC - 2.38E-4 * TC**2.0)
    return tension.item() if tension.size == 1 else tension

def vapor_conductivity(theta, theta_s, psi, temperature):
    """
    Calculate isothermal vapor conductivity.

    Parameters:
    -----------
    theta : float or array_like
        Volumetric water content [-]
    theta_s : float or array_like
        Saturated water content [-]
    psi : float or array_like
        Matric potential [cm]
    temperature : float
        Temperature [°C]

    Returns:
    --------
    kv : float or array_like
        Vapor conductivity [cm/d]
    """
    TK = temperature + 273.16
    R = 8.314       # Universal gas constant [J/(mol·K)]
    Mw = 0.018015   # Molecular mass of water [kg/mol]
    g = 9.81        # Acceleration due to gravity [m/s²]
    tfac = 86400    # Time conversion factor [s/d]

    # Diffusion coefficient of water vapor in air
    D = 2.12e-5 * (TK / 273.15)**2.0  # [m²/s]
    D = tfac * D * theta_s**(-2.0) * (theta_s - theta)**(10.0/3.0)  # [m²/d] in soil

    # Saturated vapor pressure
    rhovs = 0.001 / TK * np.exp(31.3716 - 6014.79/TK - 0.00792495*TK)  # [kg/m³]

    # Water density
    rhow = water_density(temperature)  # [kg/m³]

    MGRT = Mw * g / (R * TK)  # [1/m]
    HR = np.exp(-0.01 * MGRT * psi)  # Relative humidity, psi in [cm]

    kv = 100.0 * rhovs * MGRT * D * HR / rhow  # [cm/d]
    return kv

def film_conductivity_factor(temperature):
    """
    Calculate the factor c occurring in the film conductivity model.

    Based on Peters et al. (2021, WRR) molecular-level film flow theory.

    Parameters:
    -----------
    temperature : float
        Temperature [°C]

    Returns:
    --------
    cf : float
        Film conductivity factor [cm^(5/2)/d]
    """
    # Physical constants
    Ah = 6e-20          # Hamaker constant [J]
    g = 9.81            # [m/s²]
    epsr = 78.4         # Relative permittivity of water
    eps0 = 8.8542e-12   # Permittivity of vacuum [As/(V·m)]
    kB = 1.38065e-23    # Boltzmann constant [J/K]
    Z = 1.0             # Charge
    ec = 1.6022e-19     # Electron charge [C]
    hm = 1e3            # [m]

    rhow = water_density(temperature)    # [kg/m³]
    viscw = water_viscosity(temperature)  # [kg/(s·m)]
    TK = temperature + 273.16

    cf = 8.64e9 * (2.0/3.0) * np.pi**(7.0/3.0) * viscw**(-1) * (rhow*g)**(-1.0/6.0) * \
         (6.0/Ah)**(1.0/3.0) * (epsr*eps0/2.0)**(1.5) * \
         (kB*TK/(ec*Z))**3 * hm**(1.0/3.0)  # [cm^(5/2)/d]

    return cf

def beta_factor(temperature):
    """
    Calculate beta factor for capillary conductivity scaling.

    Based on Peters et al. (2023, HESS) for converting dimensionless
    conductivity to physical units.

    Parameters:
    -----------
    temperature : float
        Temperature [°C]

    Returns:
    --------
    beta : float
        Beta factor [cm³/d]
    """
    g = 9.81                            # [m/s²]
    sigwa = surface_tension(temperature)  # [N/m]
    viscw = water_viscosity(temperature)  # [kg/(s·m)]
    rhow = water_density(temperature)     # [kg/m³]

    beta = 8.64e10 * sigwa**2.0 / (2 * viscw * rhow * g)  # [cm³/d]
    return beta

def kelvin_equation_factor(temperature):
    """
    Calculate factor for Kelvin equation relating RH to psi.

    Parameters:
    -----------
    temperature : float
        Temperature [°C]

    Returns:
    --------
    factor : float
        Kelvin equation factor [1/cm]
    """
    TK = temperature + 273.16
    R = 8.314       # [J/(mol·K)]
    Mw = 0.018015   # [kg/mol]
    g = 9.81        # [m/s²]

    factor = Mw * g / (R * TK) * 0.01  # [1/cm] (0.01 for cm conversion)
    return factor

def get_physical_constants():
    """
    Get dictionary of physical constants used in calculations.

    Returns:
    --------
    dict : Physical constants with descriptions
    """
    return {
        'R_gas': {'value': 8.314, 'units': 'J/(mol·K)', 'description': 'Universal gas constant'},
        'M_water': {'value': 0.018015, 'units': 'kg/mol', 'description': 'Molecular mass of water'},
        'g': {'value': 9.81, 'units': 'm/s²', 'description': 'Acceleration due to gravity'},
        'k_boltzmann': {'value': 1.38065e-23, 'units': 'J/K', 'description': 'Boltzmann constant'},
        'epsilon_0': {'value': 8.8542e-12, 'units': 'As/(V·m)', 'description': 'Permittivity of vacuum'},
        'electron_charge': {'value': 1.6022e-19, 'units': 'C', 'description': 'Elementary charge'},
        'hamaker_constant': {'value': 6e-20, 'units': 'J', 'description': 'Hamaker constant for water'},
        'water_permittivity': {'value': 78.4, 'units': '-', 'description': 'Relative permittivity of water'}
    }