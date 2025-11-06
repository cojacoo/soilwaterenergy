"""
Soil hydraulic parameter databases and reference data.

This module provides access to standard parameter sets from the literature
including Carsel & Parrish (1988), Schaap & Leij (2000), and others.
"""

from .carsel_parrish import CarselParrishDB
from .soil_parameters import (
    get_soil_parameters,
    list_soil_types,
    get_default_pdi_parameters,
    extend_to_pdi_parameters,
    create_bimodal_vg_parameters,
    create_bimodal_kosugi_parameters,
    get_example_bimodal_parameters
)

__all__ = [
    'CarselParrishDB',
    'get_soil_parameters',
    'list_soil_types',
    'get_default_pdi_parameters',
    'extend_to_pdi_parameters',
    'create_bimodal_vg_parameters',
    'create_bimodal_kosugi_parameters',
    'get_example_bimodal_parameters'
]