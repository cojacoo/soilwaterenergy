"""
Harmonized soil water energy calculator

Converts observed soil water content and matric potential into free energy
using van Genuchten and Peters-Durner-Iden (PDI) retention models.

Based on MATLAB scripts:
- Potential_bucket_PDI.m
- Potential_bucket_theta.m
- soilwater_energy.ipynb
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import fsolve
from dataclasses import dataclass
from typing import Optional, Tuple, Union


@dataclass
class SoilParameters:
    """Soil hydraulic parameters for van Genuchten model"""
    ths: float  # saturated water content [m³/m³]
    thr: float  # residual water content [m³/m³]
    alpha: float  # van Genuchten alpha parameter [1/m]
    n: float  # van Genuchten n parameter [-]
    ks: Optional[float] = None  # saturated hydraulic conductivity [m/s]

    @property
    def m(self) -> float:
        """van Genuchten m parameter"""
        return 1 - 1/self.n


@dataclass
class PDIParameters:
    """Additional parameters for Peters-Durner-Iden model"""
    tau: float = -4.303  # tortuosity parameter
    omega: float = 1.02e-2  # weighting between capillary and film conductivity
    a: float = -1.5  # slope parameter
    h0: float = 1e6.8  # reference suction for oven dryness [m]


class SoilEnergyCalculator:
    """Calculate soil water energy from retention curves and time series data"""

    def __init__(self, soil_params: SoilParameters, z_gw: float, rho_g: float = 9810):
        """
        Initialize calculator

        Args:
            soil_params: Soil hydraulic parameters
            z_gw: Depth to groundwater [m]
            rho_g: Specific weight of water [N/m³]
        """
        self.soil = soil_params
        self.z_gw = z_gw
        self.rho_g = rho_g

    def van_genuchten_retention(self, psi: np.ndarray) -> np.ndarray:
        """
        van Genuchten soil water retention curve

        Args:
            psi: Matric potential [m] (negative values)

        Returns:
            theta: Volumetric water content [m³/m³]
        """
        psi = np.abs(psi)
        se = (1 + (self.soil.alpha * psi)**self.soil.n)**(-self.soil.m)
        theta = self.soil.thr + (self.soil.ths - self.soil.thr) * se
        return theta

    def van_genuchten_inverse(self, theta: np.ndarray) -> np.ndarray:
        """
        Inverse van Genuchten function (theta -> psi)

        Args:
            theta: Volumetric water content [m³/m³]

        Returns:
            psi: Matric potential [m] (negative values)
        """
        se = (theta - self.soil.thr) / (self.soil.ths - self.soil.thr)
        se = np.clip(se, 1e-10, 1-1e-10)  # avoid numerical issues
        psi = -((se**(-1/self.soil.m) - 1)**(1/self.soil.n)) / self.soil.alpha
        return psi

    def pdi_retention(self, psi: np.ndarray, pdi_params: PDIParameters) -> np.ndarray:
        """
        Peters-Durner-Iden (PDI) retention model

        Args:
            psi: Matric potential [m] (negative values)
            pdi_params: PDI model parameters

        Returns:
            theta: Volumetric water content [m³/m³]
        """
        psi = np.abs(psi)
        psi = np.maximum(psi, 1e-10)  # avoid log(0)

        # Capillary saturation (van Genuchten component)
        sat = (1 + (psi * self.soil.alpha)**self.soil.n)**(-self.soil.m)
        sat_h0 = (1 + (pdi_params.h0 * self.soil.alpha)**self.soil.n)**(-self.soil.m)
        scap = (sat - sat_h0) / (1 - sat_h0)

        # Adsorptive saturation component
        b = 0.1 + (0.2/self.soil.n**2) * (1 - np.exp(-(self.soil.thr/(self.soil.ths - self.soil.thr))**2))
        x = np.log10(psi)
        x0 = np.log10(pdi_params.h0)
        ha = 1/self.soil.alpha
        xa = np.log10(ha)

        sad = 1 + (1/(xa - x0)) * (x - xa + b * np.log(1 + np.exp((xa - x)/b)))

        # Combined PDI model
        theta = (self.soil.ths - self.soil.thr) * scap + self.soil.thr * sad
        theta = np.clip(theta, self.soil.thr, self.soil.ths)

        return theta

    def calculate_energy_curve(self, model: str = 'van_genuchten',
                             pdi_params: Optional[PDIParameters] = None,
                             n_points: int = 1000) -> pd.DataFrame:
        """
        Calculate energy state function along retention curve

        Args:
            model: 'van_genuchten' or 'pdi'
            pdi_params: PDI parameters (required if model='pdi')
            n_points: Number of points for calculation

        Returns:
            DataFrame with columns: theta, psi, E_cap, E_pot, E_free
        """
        # Create pressure head range
        psi = np.logspace(-5, 4, n_points) * -1  # negative values

        # Calculate water content
        if model == 'van_genuchten':
            theta = self.van_genuchten_retention(psi)
        elif model == 'pdi':
            if pdi_params is None:
                raise ValueError("PDI parameters required for PDI model")
            theta = self.pdi_retention(psi, pdi_params)
        else:
            raise ValueError("Model must be 'van_genuchten' or 'pdi'")

        # Calculate energy components
        E_cap = self.rho_g * theta * psi  # Capillary binding energy
        E_pot = self.rho_g * theta * self.z_gw  # Gravitational potential energy
        E_free = E_pot + E_cap  # Total free energy

        # Create DataFrame
        df = pd.DataFrame({
            'theta': theta,
            'psi': psi,
            'E_cap': E_cap,
            'E_pot': E_pot,
            'E_free': E_free,
            'rel_sat': theta / self.soil.ths
        })

        return df

    def calculate_timeseries_energy(self, theta: np.ndarray, psi: np.ndarray,
                                   theta_units: str = 'm3/m3', psi_units: str = 'm') -> pd.DataFrame:
        """
        Calculate free energy from observed time series

        Args:
            theta: Observed water content
            psi: Observed matric potential
            theta_units: Units of theta ('m3/m3' or 'percent')
            psi_units: Units of psi ('m', 'hPa', 'kPa')

        Returns:
            DataFrame with energy calculations
        """
        # Unit conversions
        if theta_units == 'percent':
            theta = theta / 100.0

        if psi_units == 'hPa':
            psi = psi / (self.rho_g / 100)  # Convert hPa to m of water
        elif psi_units == 'kPa':
            psi = psi / (self.rho_g / 1000)  # Convert kPa to m of water

        # Calculate energy components
        E_cap = self.rho_g * theta * psi
        E_pot = self.rho_g * theta * self.z_gw
        E_free = E_pot + E_cap

        df = pd.DataFrame({
            'theta': theta,
            'psi': psi,
            'E_cap': E_cap,
            'E_pot': E_pot,
            'E_free': E_free,
            'rel_sat': theta / self.soil.ths
        })

        return df

    def plot_energy_curve(self, df: pd.DataFrame, title: str = "Soil Water Energy"):
        """Plot energy state function"""
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8))

        # Find equilibrium point (minimum absolute free energy)
        eq_idx = np.argmin(np.abs(df['E_free']))

        # Plot 1: Absolute values
        mask_neg = df['E_free'] <= 0
        mask_pos = df['E_free'] > 0

        ax1.plot(df.loc[mask_neg, 'rel_sat'], np.abs(df.loc[mask_neg, 'E_free']), 'b-', linewidth=2, label='E_free < 0')
        ax1.plot(df.loc[mask_pos, 'rel_sat'], df.loc[mask_pos, 'E_free'], 'r-', linewidth=2, label='E_free > 0')
        ax1.plot(df.loc[eq_idx, 'rel_sat'], np.abs(df.loc[eq_idx, 'E_free']), 'go', markersize=8, label='Equilibrium')
        ax1.set_xlabel('Relative Saturation [-]')
        ax1.set_ylabel('|E_free| [J/m³]')
        ax1.legend()
        ax1.grid(True, alpha=0.3)
        ax1.set_title(f'{title} - Absolute Values')

        # Plot 2: Actual values
        ax2.plot(df['rel_sat'], df['E_free'], 'k-', linewidth=2, label='E_free')
        ax2.plot(df.loc[eq_idx, 'rel_sat'], df.loc[eq_idx, 'E_free'], 'go', markersize=8, label='Equilibrium')
        ax2.axhline(y=0, color='gray', linestyle='--', alpha=0.5)
        ax2.set_xlabel('Relative Saturation [-]')
        ax2.set_ylabel('E_free [J/m³]')
        ax2.legend()
        ax2.grid(True, alpha=0.3)
        ax2.set_title(f'{title} - Actual Values')

        plt.tight_layout()
        return fig

    def plot_timeseries_analysis(self, df_timeseries: pd.DataFrame, df_curve: pd.DataFrame,
                                time_col: Optional[str] = None, title: str = "Time Series Analysis"):
        """Plot time series data against theoretical energy curve"""
        fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(15, 10))

        # Plot 1: Water content time series
        if time_col and time_col in df_timeseries.columns:
            ax1.plot(df_timeseries[time_col], df_timeseries['theta'], 'b-')
            ax1.set_xlabel('Time')
        else:
            ax1.plot(df_timeseries['theta'], 'b-')
            ax1.set_xlabel('Index')
        ax1.set_ylabel('θ [m³/m³]')
        ax1.set_title('Water Content')
        ax1.grid(True, alpha=0.3)

        # Plot 2: Matric potential time series
        if time_col and time_col in df_timeseries.columns:
            ax2.plot(df_timeseries[time_col], df_timeseries['psi'], 'r-')
            ax2.set_xlabel('Time')
        else:
            ax2.plot(df_timeseries['psi'], 'r-')
            ax2.set_xlabel('Index')
        ax2.set_ylabel('ψ [m]')
        ax2.set_title('Matric Potential')
        ax2.grid(True, alpha=0.3)

        # Plot 3: Free energy time series
        if time_col and time_col in df_timeseries.columns:
            ax3.plot(df_timeseries[time_col], df_timeseries['E_free'], 'g-')
            ax3.set_xlabel('Time')
        else:
            ax3.plot(df_timeseries['E_free'], 'g-')
            ax3.set_xlabel('Index')
        ax3.set_ylabel('E_free [J/m³]')
        ax3.set_title('Free Energy')
        ax3.grid(True, alpha=0.3)

        # Plot 4: Energy-saturation relationship
        # Theoretical curve
        eq_idx = np.argmin(np.abs(df_curve['E_free']))
        mask_neg = df_curve['E_free'] <= 0
        mask_pos = df_curve['E_free'] > 0

        ax4.plot(df_curve.loc[mask_neg, 'rel_sat'], np.abs(df_curve.loc[mask_neg, 'E_free']), 'b-', linewidth=2, alpha=0.7, label='Theory (E<0)')
        ax4.plot(df_curve.loc[mask_pos, 'rel_sat'], df_curve.loc[mask_pos, 'E_free'], 'r-', linewidth=2, alpha=0.7, label='Theory (E>0)')
        ax4.plot(df_curve.loc[eq_idx, 'rel_sat'], np.abs(df_curve.loc[eq_idx, 'E_free']), 'go', markersize=8, label='Equilibrium')

        # Observed data
        scatter = ax4.scatter(df_timeseries['rel_sat'], np.abs(df_timeseries['E_free']),
                            c=range(len(df_timeseries)), cmap='viridis', alpha=0.6, s=20, label='Observed')
        ax4.set_xlabel('Relative Saturation [-]')
        ax4.set_ylabel('|E_free| [J/m³]')
        ax4.set_title('Energy vs Saturation')
        ax4.legend()
        ax4.grid(True, alpha=0.3)

        # Add colorbar for time
        cbar = plt.colorbar(scatter, ax=ax4)
        cbar.set_label('Time Index')

        plt.tight_layout()
        return fig


def create_example_soil_parameters() -> dict:
    """Create example soil parameter sets from the original scripts"""

    soils = {
        'silty_clay_loam_surface': SoilParameters(
            ths=0.599, thr=0.05, alpha=0.13, n=1.406, ks=7.3075e-5
        ),
        'silty_clay_loam_middle': SoilParameters(
            ths=0.65, thr=0.05, alpha=2.13, n=1.207, ks=3.02e-5
        ),
        'clay_loam_bottom': SoilParameters(
            ths=0.448, thr=0.05, alpha=0.235, n=1.277, ks=0.089e-5
        ),
        'sandy_loam_bs': SoilParameters(
            ths=0.39, thr=0.014, alpha=1.44, n=1.511, ks=1e-4
        )
    }

    return soils


if __name__ == "__main__":
    # Example usage

    # Create soil parameters
    soils = create_example_soil_parameters()
    soil = soils['silty_clay_loam_middle']

    # Initialize calculator
    calculator = SoilEnergyCalculator(soil, z_gw=54.0)

    # Calculate energy curves for both models
    print("Calculating van Genuchten energy curve...")
    df_vg = calculator.calculate_energy_curve(model='van_genuchten')

    print("Calculating PDI energy curve...")
    pdi_params = PDIParameters()
    df_pdi = calculator.calculate_energy_curve(model='pdi', pdi_params=pdi_params)

    # Plot comparison
    fig1 = calculator.plot_energy_curve(df_vg, "van Genuchten Model")
    fig2 = calculator.plot_energy_curve(df_pdi, "PDI Model")

    plt.show()

    # Example with synthetic time series data
    print("\nGenerating example time series analysis...")
    np.random.seed(42)
    n_obs = 100

    # Simulate realistic theta and psi values
    theta_obs = np.random.normal(0.3, 0.05, n_obs)
    theta_obs = np.clip(theta_obs, soil.thr, soil.ths)

    # Calculate corresponding psi using inverse van Genuchten
    psi_obs = calculator.van_genuchten_inverse(theta_obs)

    # Add some noise to psi
    psi_obs += np.random.normal(0, 0.5, n_obs)

    # Calculate energy from time series
    df_ts = calculator.calculate_timeseries_energy(theta_obs, psi_obs)

    # Plot analysis
    fig3 = calculator.plot_timeseries_analysis(df_ts, df_vg, title="Synthetic Time Series")

    plt.show()

    print("\nCalculation completed successfully!")
    print(f"Energy curve equilibrium point: θ/θs = {df_vg.loc[np.argmin(np.abs(df_vg['E_free'])), 'rel_sat']:.3f}")