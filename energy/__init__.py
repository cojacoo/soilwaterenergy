"""
Energy module for soil water systems

Provides functions to calculate and visualize soil water energy:
- Gravitational potential energy (E_pot)
- Capillary binding energy (E_cap)
- Total free energy (E_free = E_pot + E_cap)
"""

from .calculations import (
    calculate_energy,
    calculate_energy_curve,
    find_equilibrium,
    calculate_binding_energy,
    energy_from_timeseries,
    EnergyComponents,
    EquilibriumPoint,
    RHO_G_DEFAULT
)

from .visualization import (
    plot_energy_curve,
    plot_energy_components,
    plot_multilayer_energy,
    plot_timeseries_energy,
    plot_energy_vs_observations,
    plot_binding_energy
)

__all__ = [
    # Calculation functions
    'calculate_energy',
    'calculate_energy_curve',
    'find_equilibrium',
    'calculate_binding_energy',
    'energy_from_timeseries',

    # Data classes
    'EnergyComponents',
    'EquilibriumPoint',

    # Constants
    'RHO_G_DEFAULT',

    # Visualization functions
    'plot_energy_curve',
    'plot_energy_components',
    'plot_multilayer_energy',
    'plot_timeseries_energy',
    'plot_energy_vs_observations',
    'plot_binding_energy'
]
