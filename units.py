"""
Unit conversion utilities for soil hydraulic models.

This module handles conversions between two unit systems:
- 'hydro': Traditional hydrological units (cm, cm/d, 1/cm)
- 'SI': International System units (hPa, m/s, 1/hPa)

Author: SoilEnergy Team
"""

import numpy as np


class UnitSystem:
    """
    Container for unit system definitions and conversion factors.

    Exact conversion factors based on standard definitions:
    - 1 cm H2O = ρ × g × h = 1000 kg/m³ × 9.80665 m/s² × 0.01 m = 98.0665 Pa = 0.980665 hPa
    - 1 cm/d = (1/100 m) / (86400 s) = 1.157407407×10⁻⁷ m/s
    """

    # Exact conversion factors
    CM_TO_HPA = 0.980665          # cm H2O → hPa (exact)
    HPA_TO_CM = 1.0 / 0.980665    # hPa → cm H2O

    CMD_TO_MS = 1.157407407407407e-7  # cm/d → m/s (exact: 1/100/86400)
    MS_TO_CMD = 1.0 / 1.157407407407407e-7  # m/s → cm/d

    CM_TO_M = 0.01                # cm → m
    M_TO_CM = 100.0               # m → cm


class UnitConverter:
    """
    Handles all unit conversions between hydro and SI systems.

    Examples
    --------
    >>> # Convert parameters to internal (hydro) units
    >>> params_si = {'alpha': 0.037, 'ks': 2.4e-6}  # [1/hPa, m/s]
    >>> params_hydro = UnitConverter.params_to_hydro(params_si, 'SI')
    >>> # params_hydro = {'alpha': 0.0362, 'ks': 20.74}  # [1/cm, cm/d]

    >>> # Convert output to SI units
    >>> psi_cm = 100.0
    >>> psi_hPa = UnitConverter.output_to_SI(psi_cm, 'psi')
    >>> # psi_hPa = 98.0665
    """

    @staticmethod
    def params_to_hydro(params, units='hydro'):
        """
        Convert parameters from specified unit system to internal (hydro) units.

        Parameters
        ----------
        params : dict
            Model parameters
        units : str, default 'hydro'
            Input unit system: 'hydro' or 'SI'

        Returns
        -------
        dict : Parameters in hydro units (cm, cm/d, 1/cm)

        Notes
        -----
        Parameters that need conversion:
        - alpha, alpha1, alpha2: [1/hPa] → [1/cm]
        - ks: [m/s] → [cm/d]
        - hm, hm1, hm2: [hPa] → [cm]
        - h0: [hPa] → [cm]
        - hclip: [hPa] → [cm]

        Dimensionless parameters (thr, ths, n, sigma, w2, etc.) are unchanged.
        """
        if units == 'hydro':
            return params  # Already in hydro units

        if units not in ['SI', 'hydro']:
            raise ValueError(f"Unknown unit system: {units}. Use 'SI' or 'hydro'.")

        # Create a copy to avoid modifying original
        converted = params.copy()

        # Convert alpha parameters: [1/hPa] → [1/cm]
        # Since α×ψ must be dimensionless, if ψ changes units, α must change inversely
        # α[1/cm] = α[1/hPa] × (hPa/cm) = α[1/hPa] × 0.980665
        for alpha_key in ['alpha', 'alpha1', 'alpha2', 'afx']:
            if alpha_key in params:
                converted[alpha_key] = params[alpha_key] * UnitSystem.CM_TO_HPA

        # Convert conductivity: [m/s] → [cm/d]
        if 'ks' in params:
            converted['ks'] = params['ks'] * UnitSystem.MS_TO_CMD

        # Convert pressure head parameters: [hPa] → [cm]
        for h_key in ['hm', 'hm1', 'hm2', 'h0', 'hclip']:
            if h_key in params:
                converted[h_key] = params[h_key] * UnitSystem.HPA_TO_CM

        return converted

    @staticmethod
    def params_to_SI(params, units='hydro'):
        """
        Convert parameters from specified unit system to SI units.

        Parameters
        ----------
        params : dict
            Model parameters
        units : str, default 'hydro'
            Input unit system: 'hydro' or 'SI'

        Returns
        -------
        dict : Parameters in SI units (hPa, m/s, 1/hPa)
        """
        if units == 'SI':
            return params  # Already in SI units

        if units not in ['SI', 'hydro']:
            raise ValueError(f"Unknown unit system: {units}. Use 'SI' or 'hydro'.")

        # Create a copy to avoid modifying original
        converted = params.copy()

        # Convert alpha parameters: [1/cm] → [1/hPa]
        for alpha_key in ['alpha', 'alpha1', 'alpha2', 'afx']:
            if alpha_key in params:
                converted[alpha_key] = params[alpha_key] / UnitSystem.CM_TO_HPA

        # Convert conductivity: [cm/d] → [m/s]
        if 'ks' in params:
            converted['ks'] = params['ks'] * UnitSystem.CMD_TO_MS

        # Convert pressure head parameters: [cm] → [hPa]
        for h_key in ['hm', 'hm1', 'hm2', 'h0', 'hclip']:
            if h_key in params:
                converted[h_key] = params[h_key] * UnitSystem.CM_TO_HPA

        return converted

    @staticmethod
    def output_to_SI(value, var_type):
        """
        Convert output value from hydro to SI units.

        Parameters
        ----------
        value : float or array_like
            Value in hydro units
        var_type : str
            Type of variable: 'psi', 'ku', 'theta'

        Returns
        -------
        float or array_like : Value in SI units

        Examples
        --------
        >>> psi_cm = 100.0
        >>> psi_hPa = UnitConverter.output_to_SI(psi_cm, 'psi')
        >>> # psi_hPa = 98.0665

        >>> ku_cmd = 24.0
        >>> ku_ms = UnitConverter.output_to_SI(ku_cmd, 'ku')
        >>> # ku_ms = 2.778e-6
        """
        if var_type == 'psi':
            return np.asarray(value) * UnitSystem.CM_TO_HPA
        elif var_type == 'ku' or var_type == 'ks':
            return np.asarray(value) * UnitSystem.CMD_TO_MS
        elif var_type == 'theta':
            return value  # Dimensionless, unchanged
        else:
            raise ValueError(f"Unknown variable type: {var_type}")

    @staticmethod
    def output_from_SI(value, var_type):
        """
        Convert output value from SI to hydro units.

        Parameters
        ----------
        value : float or array_like
            Value in SI units
        var_type : str
            Type of variable: 'psi', 'ku', 'theta'

        Returns
        -------
        float or array_like : Value in hydro units
        """
        if var_type == 'psi':
            return np.asarray(value) * UnitSystem.HPA_TO_CM
        elif var_type == 'ku' or var_type == 'ks':
            return np.asarray(value) * UnitSystem.MS_TO_CMD
        elif var_type == 'theta':
            return value  # Dimensionless, unchanged
        else:
            raise ValueError(f"Unknown variable type: {var_type}")

    @staticmethod
    def normalize_theta(theta, units='hydro'):
        """
        Normalize water content, handling percentage input.

        If theta > 2, assumes it's a percentage and divides by 100.

        Parameters
        ----------
        theta : float or array_like
            Water content, either as fraction (0-1) or percentage (0-100)
        units : str, default 'hydro'
            Unit system (affects output format if needed in future)

        Returns
        -------
        float or array_like : Water content as fraction (0-1)

        Examples
        --------
        >>> theta_frac = UnitConverter.normalize_theta(0.25)
        >>> # theta_frac = 0.25 (unchanged)

        >>> theta_pct = UnitConverter.normalize_theta(25)
        >>> # theta_pct = 0.25 (converted from percentage)
        """
        theta = np.asarray(theta)

        # Check if any value suggests percentage input
        if np.any(theta > 2):
            # Convert from percentage to fraction
            theta = theta / 100.0

        return theta

    @staticmethod
    def denormalize_theta(theta, as_percentage=False):
        """
        Convert water content to percentage if requested.

        Parameters
        ----------
        theta : float or array_like
            Water content as fraction (0-1)
        as_percentage : bool, default False
            If True, return as percentage (0-100)

        Returns
        -------
        float or array_like : Water content in requested format
        """
        if as_percentage:
            return np.asarray(theta) * 100.0
        return theta


def get_unit_labels(units='hydro'):
    """
    Get axis labels with appropriate units for plotting.

    Parameters
    ----------
    units : str, default 'hydro'
        Unit system: 'hydro' or 'SI'

    Returns
    -------
    dict : Dictionary of variable labels with units

    Examples
    --------
    >>> labels = get_unit_labels('SI')
    >>> print(labels['psi'])
    'Matric Potential ψ [hPa]'
    """
    if units == 'SI':
        return {
            'theta': 'Water Content θ [-]',
            'psi': 'Matric Potential ψ [hPa]',
            'ku': 'Hydraulic Conductivity K [m/s]',
            'ks': 'Saturated Hydraulic Conductivity Ks [m/s]',
            'alpha': 'VG Parameter α [1/hPa]',
            'hm': 'Kosugi Median Head hm [hPa]',
        }
    else:  # hydro
        return {
            'theta': 'Water Content θ [-]',
            'psi': 'Matric Potential ψ [cm]',
            'ku': 'Hydraulic Conductivity K [cm/d]',
            'ks': 'Saturated Hydraulic Conductivity Ks [cm/d]',
            'alpha': 'VG Parameter α [1/cm]',
            'hm': 'Kosugi Median Head hm [cm]',
        }


def convert_parameter_bounds(bounds_hydro, to_units='SI'):
    """
    Convert parameter bounds between unit systems.

    Parameters
    ----------
    bounds_hydro : dict
        Parameter bounds in hydro units
    to_units : str, default 'SI'
        Target unit system

    Returns
    -------
    dict : Parameter bounds in target unit system
    """
    if to_units == 'hydro':
        return bounds_hydro

    bounds_SI = {}

    for param, (lower, upper) in bounds_hydro.items():
        if param in ['alpha', 'alpha1', 'alpha2', 'afx']:
            # [1/cm] → [1/hPa]
            bounds_SI[param] = (
                lower / UnitSystem.CM_TO_HPA,
                upper / UnitSystem.CM_TO_HPA
            )
        elif param == 'ks':
            # [cm/d] → [m/s]
            bounds_SI[param] = (
                lower * UnitSystem.CMD_TO_MS,
                upper * UnitSystem.CMD_TO_MS
            )
        elif param in ['hm', 'hm1', 'hm2', 'h0', 'hclip']:
            # [cm] → [hPa]
            bounds_SI[param] = (
                lower * UnitSystem.CM_TO_HPA,
                upper * UnitSystem.CM_TO_HPA
            )
        else:
            # Dimensionless parameters unchanged
            bounds_SI[param] = (lower, upper)

    return bounds_SI


# Convenience functions for common conversions
def cm_to_hPa(value):
    """Convert cm H2O to hPa."""
    return value * UnitSystem.CM_TO_HPA

def hPa_to_cm(value):
    """Convert hPa to cm H2O."""
    return value * UnitSystem.HPA_TO_CM

def cmd_to_ms(value):
    """Convert cm/d to m/s."""
    return value * UnitSystem.CMD_TO_MS

def ms_to_cmd(value):
    """Convert m/s to cm/d."""
    return value * UnitSystem.MS_TO_CMD
