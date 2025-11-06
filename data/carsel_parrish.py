"""
Carsel & Parrish (1988) parameter database.

Standard soil hydraulic parameters for 12 USDA texture classes
from Carsel, R.F., and R.S. Parrish. 1988. Developing joint
probability distributions of soil water retention characteristics.
Water Resources Research 24:755-769.
"""

import pandas as pd
import numpy as np

class CarselParrishDB:
    """Carsel & Parrish (1988) soil hydraulic parameter database."""

    def __init__(self):
        """Initialize the Carsel & Parrish parameter database."""
        # Original data from Carsel & Parrish 1988
        self.data = pd.DataFrame([
            # [Type, Silt%, Sand%, Clay%, thr, ths, alpha(1/cm), n, ks(cm/d)]
            ['clay', 30., 15., 55., 0.068, 0.38, 0.008*100., 1.09, 0.200*24.],
            ['clay_loam', 37., 30., 33., 0.095, 0.41, 0.019*100., 1.31, 0.258*24.],
            ['loam', 40., 40., 20., 0.078, 0.43, 0.036*100., 1.56, 1.042*24.],
            ['loamy_sand', 13., 81., 6., 0.057, 0.43, 0.124*100., 2.28, 14.592*24.],
            ['sand', 4., 93., 3., 0.045, 0.43, 0.145*100., 2.68, 29.700*24.],
            ['sandy_clay', 11., 48., 41., 0.100, 0.38, 0.027*100., 1.23, 0.121*24.],
            ['sandy_clay_loam', 19., 54., 27., 0.100, 0.39, 0.059*100., 1.48, 1.308*24.],
            ['silt', 85., 6., 9., 0.034, 0.46, 0.016*100., 1.37, 0.250*24.],
            ['silty_clay', 48., 6., 46., 0.070, 0.36, 0.005*100., 1.09, 0.021*24.],
            ['silty_clay_loam', 59., 8., 33., 0.089, 0.43, 0.010*100., 1.23, 0.071*24.],
            ['silt_loam', 65., 17., 18., 0.067, 0.45, 0.020*100., 1.41, 0.450*24.],
            ['sandy_loam', 26., 63., 11., 0.065, 0.41, 0.075*100., 1.89, 4.421*24.]
        ], columns=['soil_type', 'silt_pct', 'sand_pct', 'clay_pct',
                   'thr', 'ths', 'alpha', 'n', 'ks'])

        # Set soil_type as index
        self.data.set_index('soil_type', inplace=True)

        # Calculate derived parameters
        self.data['m'] = 1.0 - 1.0 / self.data['n']

        # Add aliases for compatibility
        self.aliases = {
            'c': 'clay',
            'cl': 'clay_loam',
            'l': 'loam',
            'ls': 'loamy_sand',
            's': 'sand',
            'sc': 'sandy_clay',
            'scl': 'sandy_clay_loam',
            'si': 'silt',
            'sic': 'silty_clay',
            'sicl': 'silty_clay_loam',
            'sil': 'silt_loam',
            'sl': 'sandy_loam'
        }

    def get_parameters(self, soil_type):
        """
        Get parameters for a specific soil type.

        Parameters:
        -----------
        soil_type : str
            Soil type name or alias

        Returns:
        --------
        dict : Dictionary of parameters
        """
        # Handle aliases
        if soil_type.lower() in self.aliases:
            soil_type = self.aliases[soil_type.lower()]

        if soil_type not in self.data.index:
            available = list(self.data.index) + list(self.aliases.keys())
            raise ValueError(f"Soil type '{soil_type}' not found. "
                           f"Available types: {available}")

        params = self.data.loc[soil_type].to_dict()

        # Convert to standard format
        return {
            'thr': params['thr'],
            'ths': params['ths'],
            'alpha': params['alpha'],
            'n': params['n'],
            'm': params['m'],
            'ks': params['ks'],
            'l': 0.5,  # Standard tortuosity parameter
            'texture': {
                'sand_pct': params['sand_pct'],
                'silt_pct': params['silt_pct'],
                'clay_pct': params['clay_pct']
            }
        }

    def list_soil_types(self):
        """List all available soil types."""
        return list(self.data.index) + list(self.aliases.keys())

    def get_texture_class(self, sand_pct, silt_pct, clay_pct):
        """
        Determine texture class from sand/silt/clay percentages.

        Parameters:
        -----------
        sand_pct : float
            Sand percentage
        silt_pct : float
            Silt percentage
        clay_pct : float
            Clay percentage

        Returns:
        --------
        str : Predicted texture class
        """
        # Simple texture classification
        # This is a simplified version - full USDA classification is more complex

        if clay_pct >= 40:
            if sand_pct <= 20:
                return 'clay'
            elif sand_pct <= 45:
                return 'sandy_clay'
            else:
                return 'sandy_clay'

        elif clay_pct >= 27:
            if sand_pct <= 20:
                return 'silty_clay_loam'
            elif sand_pct <= 45:
                return 'clay_loam'
            else:
                return 'sandy_clay_loam'

        elif clay_pct >= 7:
            if silt_pct >= 50:
                return 'silt_loam'
            elif sand_pct <= 52:
                return 'loam'
            else:
                return 'sandy_loam'

        else:  # clay < 7%
            if silt_pct >= 80:
                return 'silt'
            elif sand_pct >= 85:
                return 'sand'
            else:
                return 'loamy_sand'

# Global instance
carsel_parrish_db = CarselParrishDB()