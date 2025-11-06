"""
Visualization functions for soil water energy analysis
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import Optional, Union
from .calculations import EquilibriumPoint


def plot_energy_curve(
    energy_df: pd.DataFrame,
    equilibrium: Optional[EquilibriumPoint] = None,
    title: str = "Soil Water Energy Curve",
    relsat_min: float = 0.0,
    figsize: tuple = (10, 10),
    save_path: Optional[str] = None
):
    """
    Plot energy state function (MATLAB Potential_bucket style)

    Args:
        energy_df: DataFrame from calculate_energy_curve()
        equilibrium: EquilibriumPoint from find_equilibrium() (optional, will calculate if not provided)
        title: Plot title
        relsat_min: Minimum relative saturation to plot
        figsize: Figure size (width, height)
        save_path: Path to save figure (optional)

    Returns:
        matplotlib Figure object
    """
    # Calculate equilibrium if not provided
    if equilibrium is None:
        from .calculations import find_equilibrium
        equilibrium = find_equilibrium(energy_df)

    # Filter data
    mask = energy_df['rel_sat'] >= relsat_min
    df_plot = energy_df[mask].copy()

    eq_rel_sat = equilibrium.rel_sat

    # Split data at equilibrium
    mask_before_eq = df_plot['rel_sat'] <= eq_rel_sat
    mask_after_eq = df_plot['rel_sat'] >= eq_rel_sat

    # Create figure
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=figsize)

    # Plot 1: Absolute values
    if np.any(mask_before_eq):
        ax1.plot(df_plot.loc[mask_before_eq, 'rel_sat'],
                np.abs(df_plot.loc[mask_before_eq, 'E_free']),
                'b-', linewidth=2, label='E_free < 0')

    if np.any(mask_after_eq):
        ax1.plot(df_plot.loc[mask_after_eq, 'rel_sat'],
                np.abs(df_plot.loc[mask_after_eq, 'E_free']),
                'r-', linewidth=2, label='E_free > 0')

    ax1.plot(eq_rel_sat, np.abs(equilibrium.E_free),
            'go', markersize=10, label=f'Equilibrium (¸/¸s={eq_rel_sat:.3f})')

    ax1.set_xlabel('Relative Saturation ¸/¸s [-]', fontsize=14)
    ax1.set_ylabel('|E_free| = |E_pot + E_cap| [J/m³]', fontsize=14)
    ax1.legend(fontsize=12)
    ax1.grid(True, alpha=0.3)
    ax1.set_title(f'{title} - Absolute Values', fontsize=14)

    # Plot 2: Actual values
    if np.any(mask_before_eq):
        ax2.plot(df_plot.loc[mask_before_eq, 'rel_sat'],
                df_plot.loc[mask_before_eq, 'E_free'],
                'b-', linewidth=2, label='E_free < 0')

    if np.any(mask_after_eq):
        ax2.plot(df_plot.loc[mask_after_eq, 'rel_sat'],
                df_plot.loc[mask_after_eq, 'E_free'],
                'r-', linewidth=2, label='E_free > 0')

    ax2.plot(eq_rel_sat, equilibrium.E_free,
            'go', markersize=10, label=f'Equilibrium')
    ax2.axhline(y=0, color='gray', linestyle='--', alpha=0.5)

    ax2.set_xlabel('Relative Saturation ¸/¸s [-]', fontsize=14)
    ax2.set_ylabel('E_free = E_pot + E_cap [J/m³]', fontsize=14)
    ax2.legend(fontsize=12)
    ax2.grid(True, alpha=0.3)
    ax2.set_title(f'{title} - Actual Values', fontsize=14)

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')

    return fig


def plot_energy_components(
    energy_df: pd.DataFrame,
    equilibrium: Optional[EquilibriumPoint] = None,
    title: str = "Energy Components",
    figsize: tuple = (12, 6),
    save_path: Optional[str] = None
):
    """
    Plot individual energy components vs water content

    Args:
        energy_df: DataFrame from calculate_energy_curve()
        equilibrium: EquilibriumPoint (optional)
        title: Plot title
        figsize: Figure size
        save_path: Path to save figure

    Returns:
        matplotlib Figure object
    """
    if equilibrium is None:
        from .calculations import find_equilibrium
        equilibrium = find_equilibrium(energy_df)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize)

    # Plot 1: Energy vs water content
    ax1.plot(energy_df['theta'], energy_df['E_cap'], 'b-', linewidth=2, label='E_cap (capillary)')
    ax1.plot(energy_df['theta'], energy_df['E_pot'], 'g-', linewidth=2, label='E_pot (gravitational)')
    ax1.plot(energy_df['theta'], energy_df['E_free'], 'r-', linewidth=2, label='E_free (total)')
    ax1.plot(equilibrium.theta, equilibrium.E_free, 'ko', markersize=8, label='Equilibrium')
    ax1.axhline(y=0, color='gray', linestyle='--', alpha=0.3)

    ax1.set_xlabel('Water Content ¸ [m³/m³]', fontsize=12)
    ax1.set_ylabel('Energy [J/m³]', fontsize=12)
    ax1.legend(fontsize=10)
    ax1.grid(True, alpha=0.3)
    ax1.set_title('Energy Components vs ¸')

    # Plot 2: Energy vs matric potential
    ax2.semilogx(energy_df['psi'], energy_df['E_cap'], 'b-', linewidth=2, label='E_cap')
    ax2.semilogx(energy_df['psi'], energy_df['E_pot'], 'g-', linewidth=2, label='E_pot')
    ax2.semilogx(energy_df['psi'], energy_df['E_free'], 'r-', linewidth=2, label='E_free')
    ax2.axhline(y=0, color='gray', linestyle='--', alpha=0.3)

    ax2.set_xlabel('|È| [cm or hPa]', fontsize=12)
    ax2.set_ylabel('Energy [J/m³]', fontsize=12)
    ax2.legend(fontsize=10)
    ax2.grid(True, alpha=0.3)
    ax2.set_title('Energy Components vs |È|')

    plt.suptitle(title, fontsize=14, y=1.02)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')

    return fig


def plot_multilayer_energy(
    model: str,
    z_ref_values: list,
    figsize: tuple = (12, 7),
    save_path: Optional[str] = None,
    soil: Optional[str] = None,
    **params
):
    """
    Plot energy curves for multiple reference elevations

    Args:
        model: Model name
        z_ref_values: List of reference elevations [m]
        figsize: Figure size
        save_path: Path to save figure
        soil: Soil type from database
        **params: Model parameters

    Returns:
        matplotlib Figure object
    """
    from .calculations import calculate_energy_curve, find_equilibrium

    fig, ax = plt.subplots(figsize=figsize)

    for z_ref in z_ref_values:
        # Calculate energy curve
        energy_df = calculate_energy_curve(model, z_ref=z_ref, soil=soil, **params)

        # Plot free energy (convert to kJ for readability)
        ax.plot(energy_df['theta'], energy_df['E_free'] / 1000,
               label=f'z_ref = {z_ref:.1f} m', linewidth=2)

        # Mark equilibrium
        eq = find_equilibrium(energy_df)
        ax.plot(eq.theta, eq.E_free / 1000, 'v', c='gray', markersize=8)

    ax.axhline(y=0, color='black', linestyle='-', alpha=0.3, linewidth=1)
    ax.legend(fontsize=11)
    ax.set_ylabel('E_free [kJ/m³]', fontsize=14)
    ax.set_xlabel('Water Content ¸ [m³/m³]', fontsize=14)
    ax.set_title('Energy Curves for Different Reference Elevations', fontsize=14)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')

    return fig


def plot_timeseries_energy(
    ts_energy_df: pd.DataFrame,
    time_col: Optional[str] = None,
    title: str = "Time Series Energy Analysis",
    figsize: tuple = (14, 10),
    save_path: Optional[str] = None
):
    """
    Plot energy time series

    Args:
        ts_energy_df: DataFrame from energy_from_timeseries()
        time_col: Name of time column (if None, uses index)
        title: Plot title
        figsize: Figure size
        save_path: Path to save figure

    Returns:
        matplotlib Figure object
    """
    fig, axes = plt.subplots(3, 1, figsize=figsize, sharex=True)

    # Determine x-axis
    if time_col and time_col in ts_energy_df.columns:
        x_data = ts_energy_df[time_col]
        xlabel = 'Time'
    else:
        x_data = ts_energy_df.index
        xlabel = 'Time' if isinstance(ts_energy_df.index, pd.DatetimeIndex) else 'Index'

    # Plot 1: Water content
    axes[0].plot(x_data, ts_energy_df['theta'], 'b-', linewidth=1.5)
    axes[0].set_ylabel('¸ [m³/m³]', fontsize=12)
    axes[0].grid(True, alpha=0.3)
    axes[0].set_title('Water Content', fontsize=12)

    # Plot 2: Matric potential
    axes[1].plot(x_data, ts_energy_df['psi'], 'r-', linewidth=1.5)
    axes[1].set_ylabel('È [m]', fontsize=12)
    axes[1].grid(True, alpha=0.3)
    axes[1].set_title('Matric Potential', fontsize=12)

    # Plot 3: Free energy
    axes[2].plot(x_data, ts_energy_df['E_free'], 'g-', linewidth=1.5)
    axes[2].axhline(y=0, color='gray', linestyle='--', alpha=0.5)
    axes[2].set_ylabel('E_free [J/m³]', fontsize=12)
    axes[2].set_xlabel(xlabel, fontsize=12)
    axes[2].grid(True, alpha=0.3)
    axes[2].set_title('Free Energy', fontsize=12)

    plt.suptitle(title, fontsize=14, y=0.995)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')

    return fig


def plot_energy_vs_observations(
    ts_energy_df: pd.DataFrame,
    theoretical_energy_df: pd.DataFrame,
    equilibrium: Optional[EquilibriumPoint] = None,
    theta_s: float = 0.5,
    title: str = "Energy: Theory vs Observations",
    figsize: tuple = (12, 8),
    save_path: Optional[str] = None
):
    """
    Plot observed energy data against theoretical energy curve

    Args:
        ts_energy_df: DataFrame from energy_from_timeseries()
        theoretical_energy_df: DataFrame from calculate_energy_curve()
        equilibrium: EquilibriumPoint (optional)
        theta_s: Saturated water content for calculating rel_sat
        title: Plot title
        figsize: Figure size
        save_path: Path to save figure

    Returns:
        matplotlib Figure object
    """
    if equilibrium is None:
        from .calculations import find_equilibrium
        equilibrium = find_equilibrium(theoretical_energy_df)

    # Calculate relative saturation for observations
    if 'rel_sat' not in ts_energy_df.columns:
        ts_energy_df = ts_energy_df.copy()
        ts_energy_df['rel_sat'] = ts_energy_df['theta'] / theta_s

    fig, ax = plt.subplots(figsize=figsize)

    # Plot theoretical curve
    eq_rel_sat = equilibrium.rel_sat
    mask_before_eq = theoretical_energy_df['rel_sat'] <= eq_rel_sat
    mask_after_eq = theoretical_energy_df['rel_sat'] >= eq_rel_sat

    if np.any(mask_before_eq):
        ax.plot(theoretical_energy_df.loc[mask_before_eq, 'rel_sat'],
               np.abs(theoretical_energy_df.loc[mask_before_eq, 'E_free']),
               'b-', linewidth=2, alpha=0.7, label='Theory (E < 0)')

    if np.any(mask_after_eq):
        ax.plot(theoretical_energy_df.loc[mask_after_eq, 'rel_sat'],
               theoretical_energy_df.loc[mask_after_eq, 'E_free'],
               'r-', linewidth=2, alpha=0.7, label='Theory (E > 0)')

    ax.plot(eq_rel_sat, np.abs(equilibrium.E_free),
           'go', markersize=10, label='Equilibrium', zorder=10)

    # Plot observed data (colored by time)
    time_numeric = np.arange(len(ts_energy_df))
    scatter = ax.scatter(ts_energy_df['rel_sat'], np.abs(ts_energy_df['E_free']),
                        c=time_numeric, cmap='viridis', alpha=0.6, s=30,
                        label='Observed', zorder=5)

    # Colorbar
    cbar = plt.colorbar(scatter, ax=ax)
    cbar.set_label('Time Index', fontsize=12)

    ax.set_xlabel('Relative Saturation ¸/¸s [-]', fontsize=14)
    ax.set_ylabel('|E_free| [J/m³]', fontsize=14)
    ax.set_title(title, fontsize=14)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')

    return fig


def plot_binding_energy(
    binding_df: pd.DataFrame,
    z_ref_values: Optional[list] = None,
    figsize: tuple = (15, 6),
    save_path: Optional[str] = None
):
    """
    Plot binding energy analysis (following original Ubi_s approach)

    Args:
        binding_df: DataFrame from calculate_binding_energy()
        z_ref_values: List of elevations for multi-layer plot
        figsize: Figure size
        save_path: Path to save figure

    Returns:
        matplotlib Figure object
    """
    if z_ref_values is None:
        z_ref_values = [0., 1., 3., 5., 10.]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize)

    # Plot 1: Energy components
    binding_df_plot = binding_df.set_index('theta') if 'theta' in binding_df.columns else binding_df

    if 'E_grav' in binding_df_plot.columns:
        ax1.plot(binding_df_plot.index, binding_df_plot['E_grav'],
                label='Gravitational', linewidth=2)
    if 'Ubi' in binding_df_plot.columns:
        ax1.plot(binding_df_plot.index, binding_df_plot['Ubi'],
                label='Capillary (Ubi)', linewidth=2)
    if 'E_total' in binding_df_plot.columns:
        ax1.plot(binding_df_plot.index, binding_df_plot['E_total'],
                label='Total', linewidth=2, linestyle='--')

    ax1.set_ylabel('Energy [kJ/m³]', fontsize=14)
    ax1.set_xlabel('¸ [m³/m³]', fontsize=14)
    ax1.legend(fontsize=11, loc='best')
    ax1.grid(True, alpha=0.3)
    ax1.set_title('Energy Components', fontsize=13)

    # Plot 2: Different elevations
    from .calculations import calculate_binding_energy
    for z in z_ref_values:
        # Recalculate for this elevation
        df_z = binding_df.copy()
        if 'Ubi' in df_z.columns and 'theta' in df_z.columns:
            theta_vals = df_z['theta'].values
            E_layer = df_z['Ubi'].values + 9.81 * theta_vals * z

            ax2.plot(theta_vals, E_layer, label=f'z = {int(z)} m', linewidth=2)

            # Mark minimum
            idx_min = np.argmin(E_layer)
            ax2.plot(theta_vals[idx_min], E_layer[idx_min], 'v', c='gray', markersize=8)

    ax2.legend(fontsize=11, loc='best')
    ax2.set_ylabel('Total Energy [kJ/m³]', fontsize=14)
    ax2.set_xlabel('¸ [m³/m³]', fontsize=14)
    ax2.set_title('Energy at Different Elevations', fontsize=13)
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')

    return fig
