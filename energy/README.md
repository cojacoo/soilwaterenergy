# Soil Water Energy Module

This module adds soil water energy calculations to the SoilHydro package.

## Overview

The energy module calculates soil water energy components:

1. **Gravitational Potential Energy (E_pot)**
   ```
   E_pot = ρg × θ × z_ref
   ```
   where z_ref is the reference elevation (e.g., depth above groundwater table)

2. **Capillary Binding Energy (E_cap)**

   **Simple form (legacy)**:
   ```
   E_cap = ρg × θ × ψ
   ```

   **Integrated form (thermodynamically correct)**:
   ```
   E_cap = ∫ ρg × θ(ψ) dψ  from ψ_ref to ψ_current
   ```
   where ψ_ref = -2 MPa (vaporization reference point)

3. **Total Free Energy (E_free)**
   ```
   E_free = E_pot + E_cap
   ```

## Key Concepts

### Reference Points

- **z_ref**: User-defined reference elevation [m]
  - Typical: depth to groundwater table
  - Positive z_ref = elevation above reference
  - Choice affects E_pot but not E_cap

- **ψ_ref**: Vaporization point at -2 MPa ≈ -20,000 m
  - Physical reference for capillary binding energy
  - Represents the energy state at oven-dryness
  - Used in integrated energy calculations

### Equilibrium Point

The equilibrium point is where **E_free is minimized** (closest to zero). At this point:
- Gravitational and capillary forces are balanced
- Represents the natural stable water content for a given z_ref
- As z_ref increases, equilibrium water content decreases

## Usage Examples

### 1. Simple Energy Calculation

```python
import soilhydro as sh

# Calculate energy for observed data
energy = sh.calculate_energy(
    theta=0.30,  # m³/m³
    psi=-1.5,    # m (negative!)
    z_ref=50.0,  # m above groundwater
    psi_units='m'
)

print(f"E_free = {energy.E_free:.1f} J/m³")
print(f"E_cap = {energy.E_cap:.1f} J/m³")
print(f"E_pot = {energy.E_pot:.1f} J/m³")
```

### 2. Energy Curve Along Retention Curve

```python
# Calculate energy state function
df = sh.calculate_energy_curve(
    model='vg',
    z_ref=50.0,
    soil='loam'
)

# Find equilibrium
eq = sh.find_equilibrium(df)
print(f"Equilibrium at θ/θs = {eq.rel_sat:.3f}")

# Plot
sh.plot_energy_curve(df, eq, title="Loam Soil Energy")
```

### 3. Multi-Layer Analysis

```python
# Compare energy states at different depths
depths = [0., 10., 30., 50., 100.]

for z in depths:
    df = sh.calculate_energy_curve('vg', z_ref=z, soil='loam')
    eq = sh.find_equilibrium(df)
    print(f"z={z}m: θ_eq/θs = {eq.rel_sat:.3f}")

# Visualize
sh.plot_multilayer_energy('vg', z_ref_values=depths, soil='loam')
```

### 4. Time Series Energy Analysis

```python
import pandas as pd

# Load observed data
df_obs = pd.read_csv('soil_data.csv')

# Calculate energy time series
df_energy = sh.energy_from_timeseries(
    theta=df_obs['theta'],
    psi=df_obs['psi'],
    z_ref=50.0,
    psi_units='m',
    index=df_obs.index
)

# Plot
sh.plot_timeseries_energy(df_energy)
```

### 5. Integrated Binding Energy

```python
# Calculate cumulative binding energy (Ubi_s approach)
df_binding = sh.calculate_binding_energy(
    model='vg',
    z_ref=14.0,
    soil='loam',
    psi_threshold=2.0  # integrate for |ψ| > 2 m
)

# Plot components
sh.plot_binding_energy(df_binding, z_ref_values=[0., 5., 10., 20.])
```

## API Reference

### Calculation Functions

- **`calculate_energy(theta, psi, z_ref, ...)`**
  - Calculate energy from observed theta and psi
  - Returns: `EnergyComponents` object

- **`calculate_energy_curve(model, z_ref, soil, ...)`**
  - Calculate energy along retention curve
  - Returns: `DataFrame` with energy profile

- **`find_equilibrium(energy_data)`**
  - Find equilibrium point (minimum |E_free|)
  - Returns: `EquilibriumPoint` object

- **`calculate_binding_energy(model, z_ref, ...)`**
  - Calculate integrated binding energy
  - Returns: `DataFrame` with cumulative energy

- **`energy_from_timeseries(theta, psi, z_ref, ...)`**
  - Calculate energy from time series data
  - Returns: `DataFrame` with energy time series

### Visualization Functions

- **`plot_energy_curve(energy_df, equilibrium, ...)`**
  - Plot energy state function (MATLAB style)

- **`plot_energy_components(energy_df, ...)`**
  - Plot individual energy components

- **`plot_multilayer_energy(model, z_ref_values, ...)`**
  - Plot energy for multiple elevations

- **`plot_timeseries_energy(ts_energy_df, ...)`**
  - Plot energy time series

- **`plot_energy_vs_observations(ts_df, theory_df, ...)`**
  - Compare observed vs theoretical energy

- **`plot_binding_energy(binding_df, ...)`**
  - Plot cumulative binding energy

### Data Classes

- **`EnergyComponents`**: Container for energy results
  - `E_cap`: Capillary binding energy [J/m³]
  - `E_pot`: Gravitational potential energy [J/m³]
  - `E_free`: Total free energy [J/m³]
  - `theta`: Water content [m³/m³]
  - `psi`: Matric potential [m]

- **`EquilibriumPoint`**: Equilibrium state information
  - `theta`: Water content at equilibrium
  - `psi`: Matric potential at equilibrium
  - `rel_sat`: Relative saturation (θ/θs)
  - `E_free`: Free energy at equilibrium
  - `E_cap`, `E_pot`: Energy components

### Constants

- **`RHO_G_DEFAULT = 9810`**: Specific weight of water [N/m³]
  - Can be adjusted: ρg = ρ × g = 1000 kg/m³ × 9.81 m/s²

## Physical Interpretation

### Energy Units

All energies are expressed as **energy per unit volume** [J/m³]:
- Equivalent to pressure units (Pa = N/m² = J/m³)
- Represents energy density in the soil-water system

### Sign Conventions

- **θ**: Always positive (0 to θ_s)
- **ψ**: Negative for unsaturated soil (tension)
- **E_cap**: Negative (water is bound, requires energy to remove)
- **E_pot**: Sign depends on z_ref (positive above, negative below reference)
- **E_free**: Can be positive or negative

### Energy Balance

At equilibrium:
- E_free ≈ 0 (minimum absolute value)
- E_pot = -E_cap (forces balanced)
- System is in stable equilibrium

Above equilibrium (wetter):
- E_free > 0 (excess energy)
- Water tends to drain downward
- Gravitational force dominates

Below equilibrium (drier):
- E_free < 0 (energy deficit)
- Water tends to be retained/absorbed
- Capillary force dominates

## Theoretical Background

### Simple vs Integrated Energy

**Simple form** (E_cap = ρg × θ × ψ):
- Computationally fast
- Suitable for quick estimates
- Assumes constant θ during energy change
- Used in experimental scripts for convenience

**Integrated form** (E_cap = ∫ ρg × θ(ψ) dψ):
- Thermodynamically rigorous
- Accounts for changing θ along retention curve
- Proper reference at ψ_ref = -2 MPa
- Required for precise energy budgets

The integrated form recognizes that as ψ changes, θ also changes according to the retention curve, so the work done must integrate over this path.

### Applications

1. **Soil water availability**: Equilibrium predicts field capacity
2. **Irrigation management**: Energy state indicates water stress
3. **Groundwater-soil interaction**: z_ref represents water table depth
4. **Climate-soil coupling**: Energy drives evapotranspiration
5. **Hydrological modeling**: Energy-based state variable

## References

Based on experimental implementations:
- `experimental/soil_energy_harmonized.py`
- `experimental/soilwater_energy_v2.ipynb`
- MATLAB scripts: `Potential_bucket_PDI.m`, `Potential_bucket_theta.m`

Related literature:
- Van Genuchten (1980) - Retention curve
- Peters et al. (2021-2024) - PDI models
- Mualem (1976) - Hydraulic conductivity theory

## Implementation Notes

### Integration Method

The `calculate_binding_energy()` function implements the Ubi_s approach:
1. Generate theta values from residual to saturated
2. Calculate corresponding psi from retention curve
3. Integrate ρg × θ(ψ) dψ using cumulative summation
4. Apply pF threshold to avoid near-saturation numerical issues

### Numerical Considerations

- Log-spaced psi range captures full retention curve
- Equilibrium found by minimizing |E_free| (not E_free itself)
- Integration uses trapezoidal rule via cumulative sum
- pF = log10(|ψ| in cm) provides convenient scale

### Unit Handling

The module handles multiple unit systems:
- **psi**: m, cm, hPa, kPa
- **theta**: m³/m³, percent
- **Energy**: J/m³ (SI) or kJ/m³ (for plots)

Internal calculations use meters for consistency.

## Future Enhancements

Potential additions:
- [ ] Temperature-dependent ρg and surface tension
- [ ] Hysteresis in energy calculations
- [ ] Explicit vapor phase energy
- [ ] Multi-phase energy (ice, water, vapor)
- [ ] Energy-based infiltration modeling
- [ ] Coupling with heat transport

## Contact

For questions or contributions, please refer to the main SoilHydro package documentation.
