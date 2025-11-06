"""
Energy Analysis Examples for Soil Water Systems

Demonstrates:
1. Simple energy calculations (E_cap = ρg × θ × ψ)
2. Integrated energy calculations (E_cap = ∫ ρg × θ(ψ) dψ from ψ_ref to ψ)
3. Multi-layer energy analysis
4. Time series energy analysis
5. Comparison of energy approaches

Based on:
- experimental/soil_energy_harmonized.py
- experimental/soilwater_energy_v2.ipynb
- MATLAB scripts: Potential_bucket_PDI.m, Potential_bucket_theta.m
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, '..')

import soilhydro as sh

# Set random seed for reproducibility
np.random.seed(42)


def demo_simple_energy():
    """
    Demonstrate simple energy calculation: E_cap = ρg × θ × ψ

    This is the simplified form used in the experimental files for
    quick energy state estimation.
    """
    print("=" * 70)
    print("DEMO 1: Simple Energy Calculation (Legacy Method)")
    print("=" * 70)
    print("\nE_cap = ρg × θ × ψ (simplified form)")
    print("E_pot = ρg × θ × z_ref")
    print("E_free = E_pot + E_cap\n")

    # Example parameters
    theta = 0.30  # m³/m³
    psi = -1.5  # m (negative!)
    z_ref = 50.0  # m above groundwater
    rho_g = 9810  # N/m³

    # Calculate energy components
    energy = sh.calculate_energy(
        theta=theta,
        psi=psi,
        z_ref=z_ref,
        rho_g=rho_g,
        psi_units='m'
    )

    print(f"Input:")
    print(f"  θ = {theta:.3f} m³/m³")
    print(f"  ψ = {psi:.1f} m")
    print(f"  z_ref = {z_ref:.1f} m")
    print(f"\nEnergy components:")
    print(f"  E_cap = {energy.E_cap:.1f} J/m³")
    print(f"  E_pot = {energy.E_pot:.1f} J/m³")
    print(f"  E_free = {energy.E_free:.1f} J/m³")
    print("\nNote: This is the simplified form, suitable for quick calculations")
    print("      For precise thermodynamic analysis, use integrated form.\n")


def demo_energy_curve():
    """
    Demonstrate energy curve calculation along retention curve
    """
    print("=" * 70)
    print("DEMO 2: Energy Curve Along Retention Curve")
    print("=" * 70)

    # Calculate energy curve for loam soil
    print("\nCalculating energy curve for loam soil...")
    print("Model: van Genuchten")
    print("Reference elevation: z_ref = 50 m\n")

    df_energy = sh.calculate_energy_curve(
        model='vg',
        z_ref=50.0,
        soil='loam',
        units='hydro'
    )

    # Find equilibrium point
    eq = sh.find_equilibrium(df_energy)

    print(f"Equilibrium point:")
    print(f"  θ = {eq.theta:.3f} m³/m³")
    print(f"  θ/θs = {eq.rel_sat:.3f}")
    print(f"  ψ = {eq.psi:.1f} m")
    print(f"  E_free = {eq.E_free:.1f} J/m³")
    print(f"\nAt equilibrium, gravitational and capillary forces balance.")
    print(f"This represents the natural equilibrium water content for z_ref = 50 m.\n")

    # Plot
    fig = sh.plot_energy_curve(df_energy, eq, title="Loam Soil Energy (z_ref=50m)")
    plt.savefig('/tmp/energy_curve_loam.png', dpi=150, bbox_inches='tight')
    print("Plot saved to: /tmp/energy_curve_loam.png\n")
    plt.close()

    return df_energy, eq


def demo_multilayer_energy():
    """
    Demonstrate how energy changes with different reference elevations
    """
    print("=" * 70)
    print("DEMO 3: Multi-layer Energy Analysis")
    print("=" * 70)
    print("\nShowing how equilibrium water content changes with depth")
    print("(distance above groundwater table)\n")

    z_values = [0., 10., 30., 50., 100.]  # Different depths [m]

    print(f"{'z_ref [m]':<12} {'θ_eq [m³/m³]':<15} {'θ_eq/θs [-]':<15} {'E_free [J/m³]':<15}")
    print("-" * 60)

    for z in z_values:
        df = sh.calculate_energy_curve('vg', z_ref=z, soil='loam')
        eq = sh.find_equilibrium(df)
        print(f"{z:<12.1f} {eq.theta:<15.3f} {eq.rel_sat:<15.3f} {eq.E_free:<15.1f}")

    print("\nObservation: As z_ref increases (farther from groundwater),")
    print("             equilibrium water content decreases.\n")

    # Plot
    fig = sh.plot_multilayer_energy(
        model='vg',
        z_ref_values=z_values,
        soil='loam'
    )
    plt.savefig('/tmp/multilayer_energy.png', dpi=150, bbox_inches='tight')
    print("Plot saved to: /tmp/multilayer_energy.png\n")
    plt.close()


def demo_model_comparison():
    """
    Compare energy curves for different hydraulic models
    """
    print("=" * 70)
    print("DEMO 4: Model Comparison (VG vs PDI)")
    print("=" * 70)
    print("\nComparing van Genuchten and PDI models...\n")

    z_ref = 54.0  # m (from MATLAB example)

    # van Genuchten
    df_vg = sh.calculate_energy_curve('vg', z_ref=z_ref, soil='loam')
    eq_vg = sh.find_equilibrium(df_vg)

    # PDI (if parameters available)
    try:
        df_pdi = sh.calculate_energy_curve('pdi_vg', z_ref=z_ref, soil='loam')
        eq_pdi = sh.find_equilibrium(df_pdi)
        pdi_available = True
    except:
        print("PDI model: Using VG fallback (PDI parameters not fully specified)")
        df_pdi = df_vg
        eq_pdi = eq_vg
        pdi_available = False

    print(f"van Genuchten equilibrium:")
    print(f"  θ/θs = {eq_vg.rel_sat:.3f}, E_free = {eq_vg.E_free:.1f} J/m³")

    if pdi_available:
        print(f"\nPDI equilibrium:")
        print(f"  θ/θs = {eq_pdi.rel_sat:.3f}, E_free = {eq_pdi.E_free:.1f} J/m³")

    # Plot comparison
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

    # Retention curves
    ax1.semilogx(df_vg['psi'], df_vg['theta'], 'b-', linewidth=2, label='van Genuchten')
    ax1.semilogx(df_pdi['psi'], df_pdi['theta'], 'r--', linewidth=2, label='PDI')
    ax1.set_xlabel('|ψ| [cm]')
    ax1.set_ylabel('θ [m³/m³]')
    ax1.set_title('Retention Curves')
    ax1.legend()
    ax1.grid(True, alpha=0.3)

    # Energy curves
    ax2.plot(df_vg['rel_sat'], df_vg['E_free'], 'b-', linewidth=2, label='van Genuchten')
    ax2.plot(df_pdi['rel_sat'], df_pdi['E_free'], 'r--', linewidth=2, label='PDI')
    ax2.plot(eq_vg.rel_sat, eq_vg.E_free, 'bo', markersize=8)
    ax2.plot(eq_pdi.rel_sat, eq_pdi.E_free, 'ro', markersize=8)
    ax2.axhline(y=0, color='gray', linestyle='--', alpha=0.5)
    ax2.set_xlabel('Relative Saturation θ/θs [-]')
    ax2.set_ylabel('E_free [J/m³]')
    ax2.set_title('Free Energy Curves')
    ax2.legend()
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig('/tmp/model_comparison.png', dpi=150, bbox_inches='tight')
    print("\nPlot saved to: /tmp/model_comparison.png\n")
    plt.close()


def demo_timeseries_energy():
    """
    Demonstrate energy calculation from synthetic time series data
    """
    print("=" * 70)
    print("DEMO 5: Time Series Energy Analysis")
    print("=" * 70)
    print("\nGenerating synthetic time series data...\n")

    # Get loam parameters
    params = sh.get_soil_parameters('loam')
    theta_s = params['ths']
    theta_r = params['thr']

    # Generate synthetic theta time series (seasonal variation)
    n_days = 365
    time = pd.date_range('2023-01-01', periods=n_days, freq='D')

    # Simulate seasonal pattern
    theta_mean = 0.25
    theta_amp = 0.08
    theta_obs = theta_mean + theta_amp * np.sin(2 * np.pi * np.arange(n_days) / 365)
    theta_obs = np.clip(theta_obs, theta_r + 0.01, theta_s - 0.01)

    # Calculate corresponding psi using inverse retention curve
    psi_obs = sh.theta_to_psi(theta_obs, model='vg', soil='loam', units='hydro')

    # Convert psi from cm to m
    if hasattr(psi_obs, 'value'):
        psi_obs = psi_obs.value
    psi_obs_m = psi_obs / 100.0

    # Calculate energy time series
    z_ref = 50.0  # m
    df_ts = sh.energy_from_timeseries(
        theta=theta_obs,
        psi=psi_obs_m,
        z_ref=z_ref,
        psi_units='m',
        index=time
    )

    print(f"Time series statistics:")
    print(f"  Duration: {n_days} days")
    print(f"  θ range: {df_ts['theta'].min():.3f} - {df_ts['theta'].max():.3f} m³/m³")
    print(f"  ψ range: {df_ts['psi'].min():.1f} - {df_ts['psi'].max():.1f} m")
    print(f"  E_free range: {df_ts['E_free'].min():.0f} - {df_ts['E_free'].max():.0f} J/m³")
    print(f"  Mean E_free: {df_ts['E_free'].mean():.0f} ± {df_ts['E_free'].std():.0f} J/m³\n")

    # Plot time series
    fig = sh.plot_timeseries_energy(df_ts, title="Synthetic Time Series Energy")
    plt.savefig('/tmp/timeseries_energy.png', dpi=150, bbox_inches='tight')
    print("Plot saved to: /tmp/timeseries_energy.png\n")
    plt.close()

    # Plot against theoretical curve
    df_theory = sh.calculate_energy_curve('vg', z_ref=z_ref, soil='loam')
    df_ts_with_relsat = df_ts.copy()
    df_ts_with_relsat['rel_sat'] = df_ts['theta'] / theta_s

    fig = sh.plot_energy_vs_observations(
        df_ts_with_relsat,
        df_theory,
        theta_s=theta_s,
        title="Theory vs Synthetic Observations"
    )
    plt.savefig('/tmp/energy_vs_observations.png', dpi=150, bbox_inches='tight')
    print("Plot saved to: /tmp/energy_vs_observations.png\n")
    plt.close()


def demo_binding_energy():
    """
    Demonstrate cumulative binding energy calculation
    """
    print("=" * 70)
    print("DEMO 6: Cumulative Binding Energy (Ubi_s approach)")
    print("=" * 70)
    print("\nIntegrated binding energy from saturation to current state\n")

    z_ref = 14.0  # m (from experimental notebook)

    df_binding = sh.calculate_binding_energy(
        model='vg',
        z_ref=z_ref,
        soil='loam',
        psi_threshold=2.0  # Only integrate for |ψ| > 2 m
    )

    print(f"Binding energy calculation:")
    print(f"  Reference elevation: z_ref = {z_ref} m")
    print(f"  Integration threshold: |ψ| > 2.0 m")
    print(f"  Number of points: {len(df_binding)}")
    print(f"\nEnergy range:")
    print(f"  Capillary (Ubi): {df_binding['Ubi'].min():.1f} to {df_binding['Ubi'].max():.1f} kJ/m³")
    print(f"  Total: {df_binding['E_total'].min():.1f} to {df_binding['E_total'].max():.1f} kJ/m³\n")

    # Plot
    fig = sh.plot_binding_energy(df_binding, z_ref_values=[0., 5., 10., 20., 50.])
    plt.savefig('/tmp/binding_energy.png', dpi=150, bbox_inches='tight')
    print("Plot saved to: /tmp/binding_energy.png\n")
    plt.close()


def demo_energy_components():
    """
    Demonstrate visualization of energy components
    """
    print("=" * 70)
    print("DEMO 7: Energy Component Visualization")
    print("=" * 70)

    df_energy = sh.calculate_energy_curve('vg', z_ref=50.0, soil='sandy_clay')
    eq = sh.find_equilibrium(df_energy)

    print(f"\nEnergy components for sandy clay at z_ref = 50 m:")
    print(f"  At equilibrium (θ/θs = {eq.rel_sat:.3f}):")
    print(f"    E_cap = {eq.E_cap:.1f} J/m³ (capillary binding)")
    print(f"    E_pot = {eq.E_pot:.1f} J/m³ (gravitational)")
    print(f"    E_free = {eq.E_free:.1f} J/m³ (total)\n")

    fig = sh.plot_energy_components(df_energy, eq, title="Sandy Clay Energy Components")
    plt.savefig('/tmp/energy_components.png', dpi=150, bbox_inches='tight')
    print("Plot saved to: /tmp/energy_components.png\n")
    plt.close()


def main():
    """
    Run all energy analysis demonstrations
    """
    print("\n")
    print("*" * 70)
    print("*" + " " * 68 + "*")
    print("*" + "  SOIL WATER ENERGY ANALYSIS DEMONSTRATIONS".center(68) + "*")
    print("*" + " " * 68 + "*")
    print("*" * 70)
    print("\n")

    # Run demos
    demo_simple_energy()
    df_energy, eq = demo_energy_curve()
    demo_multilayer_energy()
    demo_model_comparison()
    demo_timeseries_energy()
    demo_binding_energy()
    demo_energy_components()

    print("=" * 70)
    print("ALL DEMONSTRATIONS COMPLETED SUCCESSFULLY!")
    print("=" * 70)
    print("\nGenerated plots:")
    print("  1. /tmp/energy_curve_loam.png")
    print("  2. /tmp/multilayer_energy.png")
    print("  3. /tmp/model_comparison.png")
    print("  4. /tmp/timeseries_energy.png")
    print("  5. /tmp/energy_vs_observations.png")
    print("  6. /tmp/binding_energy.png")
    print("  7. /tmp/energy_components.png")
    print("\nKey concepts demonstrated:")
    print("  • Simple energy calculation: E_cap = ρg × θ × ψ")
    print("  • Integrated energy: E_cap = ∫ ρg × θ(ψ) dψ")
    print("  • Energy equilibrium points")
    print("  • Multi-layer energy states")
    print("  • Model comparisons (VG vs PDI)")
    print("  • Time series energy analysis")
    print("  • Cumulative binding energy")
    print("\n")


if __name__ == "__main__":
    main()
