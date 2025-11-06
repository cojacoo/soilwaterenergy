"""
Result classes for soil hydraulic calculations.

This module defines structured result types for different model outputs,
particularly for PDI models that return component breakdowns.
"""

import numpy as np
from typing import Dict, Optional, Union

class HydraulicResult:
    """
    Structured result for hydraulic property calculations.

    Provides both simple scalar/array access for backward compatibility
    and detailed component breakdown for PDI models.
    """

    def __init__(self, total_value, components=None, temperature=None,
                 calculation_type=None, model=None):
        """
        Initialize hydraulic result.

        Parameters:
        -----------
        total_value : float or array_like
            Total calculated value (for backward compatibility)
        components : dict, optional
            Component breakdown {component_name: value}
        temperature : float, optional
            Temperature used in calculation
        calculation_type : str, optional
            Type of calculation ('theta', 'psi', 'ku', 'capacity', 'diffusivity')
        model : str, optional
            Model used for calculation
        """
        self._total = np.asarray(total_value)
        self._components = components or {}
        self._temperature = temperature
        self._calculation_type = calculation_type
        self._model = model

    def __float__(self):
        """Allow direct float conversion for backward compatibility."""
        return float(self._total.item())

    def __array__(self):
        """Allow direct array conversion for backward compatibility."""
        return self._total

    def __getitem__(self, key):
        """Allow array indexing for backward compatibility."""
        return self._total[key]

    def __len__(self):
        """Return length for array-like behavior."""
        return len(self._total)

    @property
    def value(self):
        """Get total value."""
        return self._total.item() if self._total.size == 1 else self._total

    @property
    def total(self):
        """Alias for value."""
        return self.value

    @property
    def components(self):
        """Get component breakdown."""
        return self._components.copy()

    @property
    def temperature(self):
        """Get temperature used in calculation."""
        return self._temperature

    @property
    def calculation_type(self):
        """Get type of calculation."""
        return self._calculation_type

    @property
    def model(self):
        """Get model used."""
        return self._model

    def get_component(self, component_name):
        """
        Get specific component value.

        Parameters:
        -----------
        component_name : str
            Name of component ('capillary', 'film', 'vapor', etc.)

        Returns:
        --------
        float or array_like : Component value
        """
        return self._components.get(component_name, 0.0)

    def has_components(self):
        """Check if result has component breakdown."""
        return bool(self._components)

    def list_components(self):
        """List available component names."""
        return list(self._components.keys())

    def __repr__(self):
        """String representation."""
        if self.has_components():
            comp_str = ", ".join(f"{k}: {v}" for k, v in self._components.items())
            return f"HydraulicResult(total={self.value}, components={{{comp_str}}})"
        else:
            return f"HydraulicResult(value={self.value})"

    def __str__(self):
        """Simple string representation."""
        return str(self.value)

    # Mathematical operations for backward compatibility
    def __add__(self, other):
        if isinstance(other, HydraulicResult):
            return self.value + other.value
        return self.value + other

    def __radd__(self, other):
        return other + self.value

    def __sub__(self, other):
        if isinstance(other, HydraulicResult):
            return self.value - other.value
        return self.value - other

    def __rsub__(self, other):
        return other - self.value

    def __mul__(self, other):
        if isinstance(other, HydraulicResult):
            return self.value * other.value
        return self.value * other

    def __rmul__(self, other):
        return other * self.value

    def __truediv__(self, other):
        if isinstance(other, HydraulicResult):
            return self.value / other.value
        return self.value / other

    def __rtruediv__(self, other):
        return other / self.value

    def __pow__(self, other):
        return self.value ** other

    def __lt__(self, other):
        if isinstance(other, HydraulicResult):
            return self.value < other.value
        return self.value < other

    def __le__(self, other):
        if isinstance(other, HydraulicResult):
            return self.value <= other.value
        return self.value <= other

    def __gt__(self, other):
        if isinstance(other, HydraulicResult):
            return self.value > other.value
        return self.value > other

    def __ge__(self, other):
        if isinstance(other, HydraulicResult):
            return self.value >= other.value
        return self.value >= other

    def __eq__(self, other):
        if isinstance(other, HydraulicResult):
            return self.value == other.value
        return self.value == other

    def __ne__(self, other):
        return not self.__eq__(other)

def create_simple_result(value, calculation_type=None, model=None):
    """
    Create simple result for non-PDI models.

    Parameters:
    -----------
    value : float or array_like
        Calculated value
    calculation_type : str, optional
        Type of calculation
    model : str, optional
        Model used

    Returns:
    --------
    float or array_like : Simple value (for backward compatibility)
    """
    # For non-PDI models, return simple values for backward compatibility
    value = np.asarray(value)
    return value.item() if value.size == 1 else value

def create_pdi_result(total_value, components, temperature=None,
                     calculation_type=None, model=None):
    """
    Create structured result for PDI models.

    Parameters:
    -----------
    total_value : float or array_like
        Total calculated value
    components : dict
        Component breakdown
    temperature : float, optional
        Temperature used
    calculation_type : str, optional
        Type of calculation
    model : str, optional
        Model used

    Returns:
    --------
    HydraulicResult : Structured result with component access
    """
    return HydraulicResult(
        total_value=total_value,
        components=components,
        temperature=temperature,
        calculation_type=calculation_type,
        model=model
    )