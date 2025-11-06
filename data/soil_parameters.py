"""
Unified interface for soil parameter databases.

This module provides a unified interface to access soil hydraulic parameters
from various databases and literature sources.
"""

from .carsel_parrish import carsel_parrish_db

# Registry of available databases
DATABASES = {
    'carsel_parrish': carsel_parrish_db,
    'default': carsel_parrish_db  # Default database
}

def get_soil_parameters(soil_type, database='default'):
    """
    Get soil hydraulic parameters for a specific soil type.

    Parameters:
    -----------
    soil_type : str
        Soil type name (e.g., 'loam', 'sandy_clay', 'c', 'sl')
    database : str, default 'default'
        Parameter database to use ('carsel_parrish', 'default')

    Returns:
    --------
    dict : Dictionary containing soil hydraulic parameters
        - thr : residual water content [-]
        - ths : saturated water content [-]
        - alpha : van Genuchten alpha parameter [1/cm]
        - n : van Genuchten n parameter [-]
        - m : van Genuchten m parameter [-] (calculated as 1-1/n)
        - ks : saturated hydraulic conductivity [cm/d]
        - l : tortuosity parameter [-]
        - texture : dict with sand/silt/clay percentages

    Examples:
    ---------
    >>> params = get_soil_parameters('loam')
    >>> params['thr']
    0.078
    >>> params = get_soil_parameters('sandy_clay', 'carsel_parrish')
    """
    if database not in DATABASES:
        available = list(DATABASES.keys())
        raise ValueError(f"Database '{database}' not found. Available: {available}")

    return DATABASES[database].get_parameters(soil_type)

def list_soil_types(database='default'):
    """
    List all available soil types in a database.

    Parameters:
    -----------
    database : str, default 'default'
        Parameter database to query

    Returns:
    --------
    list : List of available soil type names

    Examples:
    ---------
    >>> soil_types = list_soil_types()
    >>> 'loam' in soil_types
    True
    """
    if database not in DATABASES:
        available = list(DATABASES.keys())
        raise ValueError(f"Database '{database}' not found. Available: {available}")

    return DATABASES[database].list_soil_types()

def list_databases():
    """
    List all available parameter databases.

    Returns:
    --------
    list : List of available database names
    """
    return list(DATABASES.keys())

def add_custom_database(name, database_instance):
    """
    Add a custom parameter database.

    Parameters:
    -----------
    name : str
        Name for the database
    database_instance : object
        Database instance with get_parameters() and list_soil_types() methods
    """
    DATABASES[name] = database_instance

def estimate_parameters_from_texture(sand_pct, silt_pct, clay_pct, database='default'):
    """
    Estimate soil hydraulic parameters from texture composition.

    Parameters:
    -----------
    sand_pct : float
        Sand percentage
    silt_pct : float
        Silt percentage
    clay_pct : float
        Clay percentage
    database : str, default 'default'
        Parameter database to use for lookup

    Returns:
    --------
    dict : Estimated soil hydraulic parameters
    """
    if abs(sand_pct + silt_pct + clay_pct - 100) > 1e-6:
        raise ValueError("Sand, silt, and clay percentages must sum to 100")

    db = DATABASES[database]

    # Get texture class from composition
    if hasattr(db, 'get_texture_class'):
        texture_class = db.get_texture_class(sand_pct, silt_pct, clay_pct)
        return db.get_parameters(texture_class)
    else:
        raise NotImplementedError(f"Texture classification not available for {database}")

# Additional parameter estimation functions
def get_default_pdi_parameters(bimodal=False, include_options=False):
    """
    Get default additional parameters for PDI models.

    Parameters:
    -----------
    bimodal : bool, default False
        If True, returns parameters for bimodal PDI models with adjusted taus
    include_options : bool, default False
        If True, includes option strings ('optknc', 'optkc'). These are NOT
        numeric parameters and should be excluded when fitting.

    Returns:
    --------
    dict : Default PDI parameters

    Note:
    -----
    The option parameters 'optknc' and 'optkc' are configuration strings,
    not numeric parameters. They are excluded by default to avoid issues
    with parameter fitting routines.
    """
    params = {
        'h0': 1e6,           # Transition point [cm]
        'tautort': 0.5,      # Tortuosity exponent [-]
        'hclip': 6.0,        # Clipping parameter [cm]
        'af': 1.5,           # Film flow exponent [-]
    }

    # Only include option strings if explicitly requested
    if include_options:
        params['optknc'] = 'pred'    # Non-capillary option
        params['optkc'] = 'taus'      # Capillary option

    # Different taus for bimodal vs unimodal
    if bimodal:
        params['taus'] = 0.095  # Higher for bimodal (Peters 2013)
    else:
        params['taus'] = 0.062  # Standard for unimodal

    return params

def extend_to_pdi_parameters(vg_params, bimodal=False):
    """
    Extend standard vG parameters to PDI parameters.

    Parameters:
    -----------
    vg_params : dict
        Standard van Genuchten parameters
    bimodal : bool, default False
        If True, uses bimodal PDI parameters

    Returns:
    --------
    dict : Extended parameters for PDI models
    """
    pdi_params = vg_params.copy()
    pdi_params.update(get_default_pdi_parameters(bimodal=bimodal))
    return pdi_params

def create_bimodal_vg_parameters(macro_params, matrix_params, w2=0.5):
    """
    Create bimodal Van Genuchten PDI parameters from two sets of parameters.

    This function combines parameters for two pore systems (macro and matrix)
    into a single bimodal parameter set.

    Parameters:
    -----------
    macro_params : dict
        Parameters for macro pore system (system 1)
        Must contain: thr, ths, alpha, n
    matrix_params : dict
        Parameters for matrix pore system (system 2)
        Must contain: alpha, n (uses same thr, ths)
    w2 : float, default 0.5
        Weight of matrix pore system (0 < w2 < 1)
        w1 = 1 - w2 is weight of macro pore system

    Returns:
    --------
    dict : Bimodal parameter set for 'bimodal_vg' model
        Contains: thr, ths, alpha1, n1, alpha2, n2, w2, h0, taus, etc.

    Examples:
    ---------
    >>> # Create bimodal parameters from loam (macro) and clay (matrix)
    >>> macro = get_soil_parameters('loam')
    >>> matrix = get_soil_parameters('clay')
    >>> bimodal = create_bimodal_vg_parameters(macro, matrix, w2=0.3)
    >>> # Use with: theta_to_psi(0.25, model='bimodal_vg', **bimodal)
    """
    # Validate inputs
    required_macro = ['thr', 'ths', 'alpha', 'n']
    required_matrix = ['alpha', 'n']

    for param in required_macro:
        if param not in macro_params:
            raise ValueError(f"macro_params missing required parameter: {param}")

    for param in required_matrix:
        if param not in matrix_params:
            raise ValueError(f"matrix_params missing required parameter: {param}")

    if not 0 < w2 < 1:
        raise ValueError(f"w2 must be between 0 and 1, got {w2}")

    # Build bimodal parameter set
    bimodal_params = {
        'thr': macro_params['thr'],
        'ths': macro_params['ths'],
        'alpha1': macro_params['alpha'],
        'n1': macro_params['n'],
        'alpha2': matrix_params['alpha'],
        'n2': matrix_params['n'],
        'w2': w2
    }

    # Add PDI parameters with bimodal defaults
    bimodal_params.update(get_default_pdi_parameters(bimodal=True))

    return bimodal_params

def create_bimodal_kosugi_parameters(macro_params, matrix_params, w2=0.5):
    """
    Create bimodal Kosugi PDI parameters from two sets of parameters.

    This function combines parameters for two pore systems (macro and matrix)
    into a single bimodal parameter set using Kosugi model.

    Parameters:
    -----------
    macro_params : dict
        Parameters for macro pore system (system 1)
        Must contain: thr, ths, hm, sigma
    matrix_params : dict
        Parameters for matrix pore system (system 2)
        Must contain: hm, sigma (uses same thr, ths)
    w2 : float, default 0.5
        Weight of matrix pore system (0 < w2 < 1)

    Returns:
    --------
    dict : Bimodal parameter set for 'bimodal_kosugi' model
        Contains: thr, ths, hm1, sigma1, hm2, sigma2, w2, h0, taus, etc.

    Examples:
    ---------
    >>> # Create bimodal Kosugi parameters manually
    >>> macro = {'thr': 0.05, 'ths': 0.45, 'hm': 30.0, 'sigma': 2.0}
    >>> matrix = {'hm': 150.0, 'sigma': 1.5}
    >>> bimodal = create_bimodal_kosugi_parameters(macro, matrix, w2=0.4)
    """
    # Validate inputs
    required_macro = ['thr', 'ths', 'hm', 'sigma']
    required_matrix = ['hm', 'sigma']

    for param in required_macro:
        if param not in macro_params:
            raise ValueError(f"macro_params missing required parameter: {param}")

    for param in required_matrix:
        if param not in matrix_params:
            raise ValueError(f"matrix_params missing required parameter: {param}")

    if not 0 < w2 < 1:
        raise ValueError(f"w2 must be between 0 and 1, got {w2}")

    # Build bimodal parameter set
    bimodal_params = {
        'thr': macro_params['thr'],
        'ths': macro_params['ths'],
        'hm1': macro_params['hm'],
        'sigma1': macro_params['sigma'],
        'hm2': matrix_params['hm'],
        'sigma2': matrix_params['sigma'],
        'w2': w2
    }

    # Add PDI parameters with bimodal defaults
    bimodal_params.update(get_default_pdi_parameters(bimodal=True))

    return bimodal_params

def get_example_bimodal_parameters(soil_type='structured_loam', model='bimodal_vg'):
    """
    Get example bimodal parameters for common structured soils.

    These are illustrative parameters showing typical bimodal structure.
    For real applications, parameters should be fitted to measured data.

    Parameters:
    -----------
    soil_type : str, default 'structured_loam'
        Type of structured soil:
        - 'structured_loam': Loam with macropore structure
        - 'aggregated_clay': Clay with inter-aggregate macropores
        - 'cracked_soil': Soil with shrinkage cracks
    model : str, default 'bimodal_vg'
        Model type: 'bimodal_vg' or 'bimodal_kosugi'

    Returns:
    --------
    dict : Example bimodal parameter set

    Examples:
    ---------
    >>> params = get_example_bimodal_parameters('structured_loam', 'bimodal_vg')
    >>> theta = theta_to_psi(0.25, model='bimodal_vg', **params)

    Note:
    -----
    These are example parameters for demonstration purposes.
    Always fit parameters to your specific soil when possible.
    """
    examples = {
        'bimodal_vg': {
            'structured_loam': {
                'thr': 0.078,
                'ths': 0.43,
                'alpha1': 3.6,    # Macro pores (larger alpha = smaller pores)
                'n1': 2.5,        # Macro pore distribution width
                'alpha2': 0.5,    # Matrix pores
                'n2': 1.3,        # Matrix distribution width
                'w2': 0.6,        # 60% weight on matrix pores
                **get_default_pdi_parameters(bimodal=True)
            },
            'aggregated_clay': {
                'thr': 0.068,
                'ths': 0.38,
                'alpha1': 5.0,    # Inter-aggregate pores
                'n1': 3.0,
                'alpha2': 0.3,    # Intra-aggregate pores
                'n2': 1.15,
                'w2': 0.7,        # 70% weight on matrix
                **get_default_pdi_parameters(bimodal=True)
            },
            'cracked_soil': {
                'thr': 0.089,
                'ths': 0.43,
                'alpha1': 8.0,    # Cracks/macro pores
                'n1': 4.0,
                'alpha2': 0.4,    # Matrix
                'n2': 1.25,
                'w2': 0.5,        # Equal weighting
                **get_default_pdi_parameters(bimodal=True)
            }
        },
        'bimodal_kosugi': {
            'structured_loam': {
                'thr': 0.078,
                'ths': 0.43,
                'hm1': 30.0,      # Median head for macro pores [cm]
                'sigma1': 2.0,    # Wider distribution
                'hm2': 150.0,     # Median head for matrix [cm]
                'sigma2': 1.3,    # Narrower distribution
                'w2': 0.6,
                **get_default_pdi_parameters(bimodal=True)
            },
            'aggregated_clay': {
                'thr': 0.068,
                'ths': 0.38,
                'hm1': 20.0,
                'sigma1': 2.5,
                'hm2': 200.0,
                'sigma2': 1.2,
                'w2': 0.7,
                **get_default_pdi_parameters(bimodal=True)
            },
            'cracked_soil': {
                'thr': 0.089,
                'ths': 0.43,
                'hm1': 15.0,
                'sigma1': 3.0,
                'hm2': 100.0,
                'sigma2': 1.5,
                'w2': 0.5,
                **get_default_pdi_parameters(bimodal=True)
            }
        }
    }

    if model not in examples:
        raise ValueError(f"Model '{model}' not supported. Choose from: {list(examples.keys())}")

    if soil_type not in examples[model]:
        available = list(examples[model].keys())
        raise ValueError(f"Soil type '{soil_type}' not found for {model}. "
                        f"Available: {available}")

    return examples[model][soil_type]