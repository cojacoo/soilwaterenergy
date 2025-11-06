"""
Basic usage examples for the soilhydro package.

This script demonstrates basic conversions between soil hydraulic variables
using different models and soil types.
"""

import numpy as np
import matplotlib.pyplot as plt
import soilhydro as sh

def basic_conversions():
    """Demonstrate basic conversion functions."""
    print("=== Basic Soil Hydraulic Conversions ===\n")

    # Example 1: Simple conversions with soil database
    print("1. Using soil database:")
    theta = 0.25
    psi = sh.theta_to_psi(theta, model='vg', soil='loam')
    ku = sh.theta_to_ku(theta, model='vg', soil='loam')

    print(f"   Loam soil at θ = {theta}")
    print(f"   → ψ = {psi:.1f} cm")
    print(f"   → K = {ku:.3f} cm/d\n")

    # Example 2: Using custom parameters
    print("2. Using custom parameters:")
    custom_params = {
        'thr': 0.08, 'ths': 0.43, 'alpha': 0.036, 'n': 1.56, 'ks': 25.0
    }

    theta = 0.30
    psi = sh.theta_to_psi(theta, model='vg', **custom_params)
    ku = sh.theta_to_ku(theta, model='vg', **custom_params)

    print(f"   Custom soil at θ = {theta}")
    print(f"   → ψ = {psi:.1f} cm")
    print(f"   → K = {ku:.3f} cm/d\n")

    # Example 3: Array inputs
    print("3. Array inputs:")
    theta_array = np.array([0.1, 0.2, 0.3, 0.4])
    psi_array = sh.theta_to_psi(theta_array, model='vg', soil='sandy_clay')

    print("   Sandy clay soil:")
    for t, p in zip(theta_array, psi_array):
        print(f"   θ = {t:.1f} → ψ = {p:.1f} cm")
    print()

def compare_models():
    """Compare different soil hydraulic models."""
    print("=== Model Comparison ===\n")

    # Create psi range
    psi = np.logspace(0, 4, 50)  # 1 to 10000 cm

    # Calculate theta for different models
    theta_vg = sh.psi_to_theta(psi, model='vg', soil='loam')
    theta_kosugi = sh.psi_to_theta(psi, model='kosugi', thr=0.078, ths=0.43,
                                  hm=50, sigma=1.0)

    # Try PDI model (with additional parameters)
    try:
        theta_pdi = sh.psi_to_theta(psi, model='pdi_vg', soil='loam',
                                   h0=1e6, taus=0.062, tautort=0.5,
                                   hclip=6.0, af=1.5)
    except:
        print("PDI model not fully implemented yet")
        theta_pdi = None

    # Plot comparison
    plt.figure(figsize=(10, 6))

    plt.subplot(1, 2, 1)
    plt.semilogx(psi, theta_vg, 'b-', label='Van Genuchten', linewidth=2)
    plt.semilogx(psi, theta_kosugi, 'r--', label='Kosugi', linewidth=2)
    if theta_pdi is not None:
        plt.semilogx(psi, theta_pdi, 'g:', label='PDI-VG', linewidth=2)

    plt.xlabel('Matric Potential ψ [cm]')
    plt.ylabel('Water Content θ [-]')
    plt.title('Water Retention Curves')
    plt.grid(True, alpha=0.3)
    plt.legend()

    # Calculate hydraulic conductivity
    ku_vg = sh.psi_to_ku(psi, model='vg', soil='loam')
    ku_kosugi = sh.psi_to_ku(psi, model='kosugi', thr=0.078, ths=0.43,
                            hm=50, sigma=1.0, ks=25.0)

    plt.subplot(1, 2, 2)
    plt.loglog(psi, ku_vg, 'b-', label='Van Genuchten', linewidth=2)
    plt.loglog(psi, ku_kosugi, 'r--', label='Kosugi', linewidth=2)

    plt.xlabel('Matric Potential ψ [cm]')
    plt.ylabel('Hydraulic Conductivity K [cm/d]')
    plt.title('Hydraulic Conductivity Curves')
    plt.grid(True, alpha=0.3)
    plt.legend()

    plt.tight_layout()
    plt.savefig('model_comparison.png', dpi=150, bbox_inches='tight')
    plt.show()

    print("Model comparison plot saved as 'model_comparison.png'\n")

def comprehensive_properties():
    """Demonstrate comprehensive property calculation."""
    print("=== Comprehensive Property Calculation ===\n")

    theta = 0.25
    result = sh.calculate_properties(theta=theta, model='vg', soil='loam')

    print(f"Input: θ = {theta}")
    print(f"Results for loam soil (Van Genuchten model):")
    print(f"   Water content:     θ = {result['theta']:.3f} [-]")
    print(f"   Matric potential:  ψ = {result['psi']:.1f} [cm]")
    print(f"   Hydraulic conduct: K = {result['ku']:.3f} [cm/d]")
    print(f"   Water capacity:    C = {result['capacity']:.6f} [1/cm]")
    print(f"   Diffusivity:       D = {result['diffusivity']:.3f} [cm²/d]")
    print(f"   Model used:        {result['model']}")
    print(f"   Temperature:       {result['temperature']} °C\n")

def soil_database_demo():
    """Demonstrate soil database functionality."""
    print("=== Soil Database Demo ===\n")

    print("Available soil types:")
    soil_types = sh.list_soil_types()
    for i, soil in enumerate(soil_types):
        print(f"   {i+1:2d}. {soil}")
    print()

    print("Available models:")
    models = sh.list_models()
    for i, model in enumerate(models):
        print(f"   {i+1}. {model}")
    print()

    # Show parameters for a few soil types
    example_soils = ['loam', 'sand', 'clay']
    print("Example soil parameters:")

    for soil in example_soils:
        params = sh.get_soil_parameters(soil)
        print(f"   {soil.upper()}:")
        print(f"      θr = {params['thr']:.3f}, θs = {params['ths']:.3f}")
        print(f"      α = {params['alpha']:.3f} cm⁻¹, n = {params['n']:.2f}")
        print(f"      Ks = {params['ks']:.1f} cm/d")
    print()

def temperature_effects():
    """Demonstrate temperature effects (for PDI models)."""
    print("=== Temperature Effects ===\n")

    theta = 0.2
    temperatures = [5, 10, 20, 30, 40]  # °C

    print("Temperature effects on soil hydraulic properties:")
    print("Temperature [°C]  |  ψ [cm]  |  K [cm/d]")
    print("-" * 40)

    for temp in temperatures:
        try:
            psi = sh.theta_to_psi(theta, model='pdi_vg', soil='loam',
                                 temperature=temp, h0=1e6, taus=0.062,
                                 tautort=0.5, hclip=6.0, af=1.5)
            ku = sh.theta_to_ku(theta, model='pdi_vg', soil='loam',
                               temperature=temp, h0=1e6, taus=0.062,
                               tautort=0.5, hclip=6.0, af=1.5)
            print(f"     {temp:2d}           |  {psi:6.1f}  |  {ku:7.3f}")
        except:
            # Fallback to VG model if PDI not working
            psi = sh.theta_to_psi(theta, model='vg', soil='loam', temperature=temp)
            ku = sh.theta_to_ku(theta, model='vg', soil='loam', temperature=temp)
            print(f"     {temp:2d}           |  {psi:6.1f}  |  {ku:7.3f} (VG)")

    print()

if __name__ == "__main__":
    # Run all examples
    basic_conversions()
    compare_models()
    comprehensive_properties()
    soil_database_demo()
    temperature_effects()

    print("=== Examples completed successfully! ===")