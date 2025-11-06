"""
Energy calculations for soil water systems

Calculates soil water energy components:
- E_pot: Gravitational potential energy = Ág × ¸ × z_ref
- E_cap: Capillary binding energy = Ág × ¸ × È
- E_free: Total free energy = E_pot + E_cap

Based on experimental implementations:
- soil_energy_harmonized.py
- soilwater_energy_v2.ipynb
- MATLAB scripts: Potential_bucket_PDI.m, Potential_bucket_theta.m
"""

import numpy as np
import pandas as pd
from typing import Optional, Union, Dict, Tuple
from dataclasses import dataclass

# Import core soilhydro functionality
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
from core.conversions import SoilHydraulicConverter
from core.parameters import ParameterManager
from units import UnitConverter


# Physical constants
RHO_WATER = 1000.0  # kg/m³
G_ACCEL = 9.81  # m/s²
RHO_G_DEFAULT = RHO_WATER * G_ACCEL  # 9810 N/m³


@dataclass
class EnergyComponents:
    """Container for energy calculation results"""
    E_cap: Union[float, np.ndarray]  # Capillary binding energy [J/m³]
    E_pot: Union[float, np.ndarray]  # Gravitational potential energy [J/m³]
    E_free: Union[float, np.ndarray]  # Total free energy [J/m³]
    theta: Union[float, np.ndarray]  # Water content [m³/m³]
    psi: Union[float, np.ndarray]  # Matric potential [m or cm depending on units]

    def __repr__(self):
        if isinstance(self.E_free, np.ndarray):
            return (f"EnergyComponents(E_free: {self.E_free.min():.1f} to {self.E_free.max():.1f} J/m³, "
                   f"n={len(self.E_free)} points)")
        return (f"EnergyComponents(E_free={self.E_free:.1f} J/m³, "
               f"E_pot={self.E_pot:.1f} J/m³, E_cap={self.E_cap:.1f} J/m³)")


@dataclass
class EquilibriumPoint:
    """Equilibrium point where free energy is minimized"""
    index: int
    theta: float
    psi: float
    rel_sat: float
    E_free: float
    E_cap: float
    E_pot: float

    def __repr__(self):
        return (f"EquilibriumPoint(¸={self.theta:.3f}, È={self.psi:.1f}, "
               f"¸/¸s={self.rel_sat:.3f}, E_free={self.E_free:.1f} J/m³)")


def calculate_energy(
    theta: Union[float, np.ndarray] = None,
    psi: Union[float, np.ndarray] = None,
    z_ref: float = 0.0,
    rho_g: float = RHO_G_DEFAULT,
    theta_units: str = 'm3/m3',
    psi_units: str = 'm'
) -> EnergyComponents:
    """
    Calculate soil water energy components from observed data

    Args:
        theta: Volumetric water content [m³/m³ or %]
        psi: Matric potential [m, cm, hPa, or kPa]
        z_ref: Reference elevation (e.g., depth to groundwater) [m]
               Positive z_ref means elevation above reference point
        rho_g: Specific weight of water [N/m³] (default: 9810)
        theta_units: 'm3/m3' or 'percent'
        psi_units: 'm', 'cm', 'hPa', or 'kPa'

    Returns:
        EnergyComponents with E_cap, E_pot, E_free, theta, psi

    Notes:
        - E_pot = Ág × ¸ × z_ref (gravitational potential energy)
        - E_cap = Ág × ¸ × È (capillary binding energy, È typically negative)
        - E_free = E_pot + E_cap (total free energy)
        - Reference point z_ref=0 can be chosen arbitrarily (e.g., groundwater table)

    Example:
        >>> energy = calculate_energy(theta=0.30, psi=-1.5, z_ref=10.0)
        >>> print(energy.E_free)
    """
    if theta is None or psi is None:
        raise ValueError("Both theta and psi must be provided")

    # Convert to numpy arrays
    theta = np.atleast_1d(theta)
    psi = np.atleast_1d(psi)

    if len(theta) != len(psi):
        raise ValueError(f"theta and psi must have same length (got {len(theta)} and {len(psi)})")

    # Unit conversions
    if theta_units == 'percent':
        theta = theta / 100.0
    elif theta_units != 'm3/m3':
        raise ValueError(f"theta_units must be 'm3/m3' or 'percent', got '{theta_units}'")

    # Convert psi to meters
    if psi_units == 'cm':
        psi = psi / 100.0  # cm to m
    elif psi_units == 'hPa':
        psi = psi / (rho_g / 100.0)  # hPa to m
    elif psi_units == 'kPa':
        psi = psi / (rho_g / 1000.0)  # kPa to m
    elif psi_units != 'm':
        raise ValueError(f"psi_units must be 'm', 'cm', 'hPa', or 'kPa', got '{psi_units}'")

    # Calculate energy components
    E_cap = rho_g * theta * psi  # Capillary binding energy
    E_pot = rho_g * theta * z_ref  # Gravitational potential energy
    E_free = E_pot + E_cap  # Total free energy

    # Return scalar if input was scalar
    if len(theta) == 1:
        return EnergyComponents(
            E_cap=float(E_cap[0]),
            E_pot=float(E_pot[0]),
            E_free=float(E_free[0]),
            theta=float(theta[0]),
            psi=float(psi[0])
        )

    return EnergyComponents(
        E_cap=E_cap,
        E_pot=E_pot,
        E_free=E_free,
        theta=theta,
        psi=psi
    )


def calculate_energy_curve(
    model: str,
    z_ref: float = 0.0,
    rho_g: float = RHO_G_DEFAULT,
    psi_range: Tuple[float, float] = (1e-5, 1e4),
    n_points: int = 1000,
    units: str = 'hydro',
    soil: Optional[str] = None,
    **params
) -> pd.DataFrame:
    """
    Calculate energy state function along soil water retention curve

    Args:
        model: Model name ('vg', 'kosugi', 'pdi_vg', 'bimodal_vg', etc.)
        z_ref: Reference elevation [m] (e.g., depth to groundwater)
        rho_g: Specific weight of water [N/m³]
        psi_range: Range of |È| values [cm or hPa depending on units]
        n_points: Number of points along curve
        units: 'hydro' (cm, cm/d) or 'SI' (hPa, m/s)
        soil: Soil type from database (alternative to providing params)
        **params: Model parameters (thr, ths, alpha, n, ks, etc.)

    Returns:
        DataFrame with columns:
        - psi: Matric potential (positive values)
        - psi_negative: Matric potential (negative convention)
        - theta: Water content
        - rel_sat: Relative saturation (¸/¸s)
        - E_cap: Capillary binding energy
        - E_pot: Gravitational potential energy
        - E_free: Total free energy

    Example:
        >>> df = calculate_energy_curve('vg', z_ref=50.0, soil='loam')
        >>> eq = find_equilibrium(df)
        >>> print(f"Equilibrium at ¸/¸s = {eq.rel_sat:.3f}")
    """
    # Get parameters
    param_manager = ParameterManager()
    model_params = param_manager.get_parameters(model, soil, params)

    # Create psi range (positive values)
    psi_positive = np.logspace(np.log10(psi_range[0]), np.log10(psi_range[1]), n_points)

    # Get converter
    converter = SoilHydraulicConverter(model, model_params, units)

    # Calculate theta from psi
    theta = converter.psi_to_theta(psi_positive)

    # Handle HydraulicResult objects
    if hasattr(theta, 'value'):
        theta = theta.value

    # Convert psi to meters for energy calculation
    if units == 'hydro':
        psi_m = psi_positive / 100.0  # cm to m
    else:  # SI
        psi_m = psi_positive / (rho_g / 100.0)  # hPa to m

    # Calculate energy components
    # Note: psi is negative in the energy equation
    E_cap = rho_g * theta * (-psi_m)
    E_pot = rho_g * theta * z_ref
    E_free = E_pot + E_cap

    # Get theta_s for relative saturation
    theta_s = model_params.get('ths', np.max(theta))

    return pd.DataFrame({
        'psi': psi_positive,
        'psi_negative': -psi_m,
        'theta': theta,
        'rel_sat': theta / theta_s,
        'E_cap': E_cap,
        'E_pot': E_pot,
        'E_free': E_free
    })


def find_equilibrium(
    energy_data: Union[pd.DataFrame, EnergyComponents]
) -> EquilibriumPoint:
    """
    Find equilibrium point where free energy is minimized

    Args:
        energy_data: DataFrame from calculate_energy_curve() or EnergyComponents

    Returns:
        EquilibriumPoint with equilibrium state information

    Example:
        >>> df = calculate_energy_curve('vg', z_ref=50.0, soil='loam')
        >>> eq = find_equilibrium(df)
        >>> print(eq)
    """
    if isinstance(energy_data, pd.DataFrame):
        # Find minimum absolute free energy
        eq_idx = np.argmin(np.abs(energy_data['E_free']))

        return EquilibriumPoint(
            index=eq_idx,
            theta=energy_data.loc[eq_idx, 'theta'],
            psi=energy_data.loc[eq_idx, 'psi_negative'],
            rel_sat=energy_data.loc[eq_idx, 'rel_sat'],
            E_free=energy_data.loc[eq_idx, 'E_free'],
            E_cap=energy_data.loc[eq_idx, 'E_cap'],
            E_pot=energy_data.loc[eq_idx, 'E_pot']
        )
    elif isinstance(energy_data, EnergyComponents):
        # For scalar, just return it
        if isinstance(energy_data.E_free, (int, float)):
            theta_s = 0.5  # Default if unknown
            return EquilibriumPoint(
                index=0,
                theta=energy_data.theta,
                psi=energy_data.psi,
                rel_sat=energy_data.theta / theta_s,
                E_free=energy_data.E_free,
                E_cap=energy_data.E_cap,
                E_pot=energy_data.E_pot
            )
        # For array, find minimum
        eq_idx = np.argmin(np.abs(energy_data.E_free))
        theta_s = np.max(energy_data.theta)

        return EquilibriumPoint(
            index=eq_idx,
            theta=energy_data.theta[eq_idx],
            psi=energy_data.psi[eq_idx],
            rel_sat=energy_data.theta[eq_idx] / theta_s,
            E_free=energy_data.E_free[eq_idx],
            E_cap=energy_data.E_cap[eq_idx],
            E_pot=energy_data.E_pot[eq_idx]
        )
    else:
        raise TypeError("energy_data must be DataFrame or EnergyComponents")


def calculate_binding_energy(
    model: str,
    z_ref: float = 0.0,
    n_points: int = 1000,
    psi_threshold: float = 2.0,
    units: str = 'hydro',
    soil: Optional[str] = None,
    **params
) -> pd.DataFrame:
    """
    Calculate cumulative binding energy (following Ubi_s approach)

    This integrates the capillary binding energy from saturation to any
    given water content, providing the work needed to remove water.

    Args:
        model: Model name
        z_ref: Reference elevation [m]
        n_points: Number of integration points
        psi_threshold: Only integrate for |È| > threshold [m]
        units: 'hydro' or 'SI'
        soil: Soil type from database
        **params: Model parameters

    Returns:
        DataFrame with cumulative binding energy analysis
    """
    # Get parameters
    param_manager = ParameterManager()
    model_params = param_manager.get_parameters(model, soil, params)

    theta_s = model_params['ths']
    theta_r = model_params.get('thr', 0.0)

    # Create relative saturation range
    rel_sat = np.linspace(0.0001, 0.9999, n_points)
    theta = theta_r + (theta_s - theta_r) * rel_sat

    # Get converter
    converter = SoilHydraulicConverter(model, model_params, units)

    # Calculate psi from theta
    psi_calc = converter.theta_to_psi(theta)
    if hasattr(psi_calc, 'value'):
        psi_calc = psi_calc.value

    # Convert to meters (absolute values)
    if units == 'hydro':
        psi_m = np.abs(psi_calc) / 100.0  # cm to m
    else:  # SI
        psi_m = np.abs(psi_calc) / (RHO_G_DEFAULT / 100.0)  # hPa to m

    # Filter by threshold
    mask = psi_m > psi_threshold
    theta_filt = theta[mask]
    psi_filt = psi_m[mask]

    # Calculate cumulative binding energy
    dth = np.diff(theta_filt)[0] if len(theta_filt) > 1 else 0.01
    dm = RHO_WATER * dth * 1.0 * G_ACCEL  # Mass element [kg/m²] × g

    # Cumulative sum (from dry to wet, then reverse)
    Ubi_cumulative = dm * np.cumsum(psi_filt[::-1])[::-1]
    Ubi = (Ubi_cumulative - Ubi_cumulative[0]) / 1000.0  # Convert to kJ/m³

    # Alternative formulation
    Ubi2 = psi_filt * theta_filt * G_ACCEL

    # Gravitational and total energy
    E_grav = G_ACCEL * theta_filt * z_ref
    E_total = Ubi + E_grav

    # pF scale
    pF = np.log10(psi_filt * G_ACCEL * 10.0)  # pF = log10(|È| in cm)

    return pd.DataFrame({
        'theta': theta_filt,
        'psi': -psi_filt,  # Negative convention
        'pF': pF,
        'Ubi': Ubi,
        'Ubi2': Ubi2,
        'E_grav': E_grav,
        'E_total': E_total,
        'rel_sat': theta_filt / theta_s
    })


def energy_from_timeseries(
    theta: Union[np.ndarray, pd.Series],
    psi: Union[np.ndarray, pd.Series],
    z_ref: float = 0.0,
    rho_g: float = RHO_G_DEFAULT,
    theta_units: str = 'm3/m3',
    psi_units: str = 'm',
    theta_bias: float = 0.0,
    index: Optional[pd.Index] = None
) -> pd.DataFrame:
    """
    Calculate energy time series from observed theta and psi data

    Args:
        theta: Water content time series
        psi: Matric potential time series
        z_ref: Reference elevation [m]
        rho_g: Specific weight of water [N/m³]
        theta_units: 'm3/m3' or 'percent'
        psi_units: 'm', 'cm', 'hPa', or 'kPa'
        theta_bias: Bias correction to add to theta
        index: Time index for DataFrame

    Returns:
        DataFrame with time series energy analysis
    """
    # Convert to arrays
    if isinstance(theta, pd.Series):
        if index is None:
            index = theta.index
        theta = theta.values
    if isinstance(psi, pd.Series):
        psi = psi.values

    # Calculate energy
    energy = calculate_energy(
        theta=theta,
        psi=psi,
        z_ref=z_ref,
        rho_g=rho_g,
        theta_units=theta_units,
        psi_units=psi_units
    )

    # Apply bias if needed
    if theta_bias != 0.0:
        energy.theta = energy.theta + theta_bias
        # Recalculate energies with biased theta
        energy.E_cap = rho_g * energy.theta * energy.psi
        energy.E_pot = rho_g * energy.theta * z_ref
        energy.E_free = energy.E_pot + energy.E_cap

    # Create DataFrame
    df = pd.DataFrame({
        'theta': energy.theta,
        'psi': energy.psi,
        'E_cap': energy.E_cap,
        'E_pot': energy.E_pot,
        'E_free': energy.E_free
    })

    if index is not None:
        df.index = index

    return df
