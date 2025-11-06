"""
Data preprocessing utilities for soil hydraulic parameter fitting.

This module provides functions for preparing and preprocessing observational
data before parameter fitting, including binning data in logarithmic space
to handle imbalanced data distributions.
"""

import numpy as np
import warnings


def bin_hydraulic_data(psi_obs, theta_obs=None, ku_obs=None,
                       n_bins=10, bin_method='mean',
                       psi_range=None, return_metadata=False):
    """
    Bin hydraulic data in log(psi) space to balance wet and dry range representation.

    This function addresses the common problem where retention curve data has many
    points in the wet range (low psi) but few in the dry range (high psi). By
    binning in logarithmic space and computing representative values per bin,
    it creates a more balanced dataset for parameter fitting.

    Parameters:
    -----------
    psi_obs : array-like
        Observed pressure head values [cm or hPa]
    theta_obs : array-like, optional
        Observed water content values [-]
    ku_obs : array-like, optional
        Observed unsaturated hydraulic conductivity values [cm/d or m/s]
    n_bins : int, default 10
        Number of bins to create in log(psi) space
    bin_method : str, default 'mean'
        Method for aggregating data within bins:
        - 'mean': Arithmetic mean
        - 'median': Median value (robust to outliers)
        - 'geometric_mean': Geometric mean (for log-normally distributed data)
    psi_range : tuple, optional
        (psi_min, psi_max) for bin edges. If None, uses data range with padding
    return_metadata : bool, default False
        If True, return dictionary includes metadata about binning (edges, counts, std)

    Returns:
    --------
    dict : Dictionary containing binned data:
        - 'psi': Binned pressure head values
        - 'theta': Binned water content values (if theta_obs provided)
        - 'ku': Binned conductivity values (if ku_obs provided)
        - 'weights': Weight for each bin (number of original points)
        - 'metadata': Binning metadata (if return_metadata=True)

    Notes:
    ------
    - Bins are created evenly spaced in log10(psi) space
    - Empty bins are excluded from output
    - Bin weights reflect the number of original data points in each bin
    - All psi values must be positive (required for logarithm)

    Examples:
    ---------
    Basic binning of retention curve data:

    >>> psi_obs = np.array([10, 15, 20, 30, 50, 100, 500, 1000, 5000, 15000])
    >>> theta_obs = np.array([0.40, 0.38, 0.36, 0.32, 0.28, 0.24, 0.18, 0.15, 0.10, 0.08])
    >>> binned = bin_hydraulic_data(psi_obs, theta_obs, n_bins=5)
    >>> print(f"Original points: {len(psi_obs)}, Binned points: {len(binned['psi'])}")

    With metadata:

    >>> binned = bin_hydraulic_data(psi_obs, theta_obs, n_bins=5, return_metadata=True)
    >>> print(binned['metadata']['bin_counts'])

    Using median for robust aggregation:

    >>> binned = bin_hydraulic_data(psi_obs, theta_obs, bin_method='median')
    """
    # Input validation
    psi_obs = np.asarray(psi_obs)

    if len(psi_obs) == 0:
        raise ValueError("psi_obs cannot be empty")

    if np.any(psi_obs <= 0):
        raise ValueError("All psi values must be positive for logarithmic binning")

    if theta_obs is not None:
        theta_obs = np.asarray(theta_obs)
        if len(theta_obs) != len(psi_obs):
            raise ValueError(f"theta_obs length ({len(theta_obs)}) must match psi_obs length ({len(psi_obs)})")

    if ku_obs is not None:
        ku_obs = np.asarray(ku_obs)
        if len(ku_obs) != len(psi_obs):
            raise ValueError(f"ku_obs length ({len(ku_obs)}) must match psi_obs length ({len(psi_obs)})")

    if bin_method not in ['mean', 'median', 'geometric_mean']:
        raise ValueError(f"bin_method must be 'mean', 'median', or 'geometric_mean', got '{bin_method}'")

    # Determine bin edges in log space
    if psi_range is None:
        # Use data range with small padding
        log_psi_min = np.log10(psi_obs.min()) - 0.05
        log_psi_max = np.log10(psi_obs.max()) + 0.05
    else:
        log_psi_min = np.log10(psi_range[0])
        log_psi_max = np.log10(psi_range[1])

    # Create bin edges evenly spaced in log space
    log_bin_edges = np.linspace(log_psi_min, log_psi_max, n_bins + 1)
    bin_edges = 10 ** log_bin_edges

    # Assign each data point to a bin
    bin_indices = np.digitize(psi_obs, bin_edges) - 1

    # Clip to valid range [0, n_bins-1]
    bin_indices = np.clip(bin_indices, 0, n_bins - 1)

    # Initialize output arrays
    binned_psi = []
    binned_theta = [] if theta_obs is not None else None
    binned_ku = [] if ku_obs is not None else None
    bin_weights = []
    bin_counts = []
    bin_std_psi = []
    bin_std_theta = [] if theta_obs is not None else None

    # Process each bin
    for i in range(n_bins):
        # Find points in this bin
        mask = bin_indices == i
        n_in_bin = np.sum(mask)

        if n_in_bin == 0:
            # Skip empty bins
            continue

        psi_in_bin = psi_obs[mask]

        # Aggregate psi values
        if bin_method == 'mean':
            agg_psi = np.mean(psi_in_bin)
        elif bin_method == 'median':
            agg_psi = np.median(psi_in_bin)
        elif bin_method == 'geometric_mean':
            agg_psi = np.exp(np.mean(np.log(psi_in_bin)))

        binned_psi.append(agg_psi)
        bin_weights.append(n_in_bin)
        bin_counts.append(n_in_bin)
        bin_std_psi.append(np.std(psi_in_bin) if n_in_bin > 1 else 0.0)

        # Aggregate theta values
        if theta_obs is not None:
            theta_in_bin = theta_obs[mask]
            if bin_method == 'mean':
                agg_theta = np.mean(theta_in_bin)
            elif bin_method == 'median':
                agg_theta = np.median(theta_in_bin)
            elif bin_method == 'geometric_mean':
                # For theta, use arithmetic mean (geometric mean doesn't make sense for [-] values)
                agg_theta = np.mean(theta_in_bin)

            binned_theta.append(agg_theta)
            if bin_std_theta is not None:
                bin_std_theta.append(np.std(theta_in_bin) if n_in_bin > 1 else 0.0)

        # Aggregate ku values
        if ku_obs is not None:
            ku_in_bin = ku_obs[mask]
            if bin_method == 'mean':
                agg_ku = np.mean(ku_in_bin)
            elif bin_method == 'median':
                agg_ku = np.median(ku_in_bin)
            elif bin_method == 'geometric_mean':
                # Geometric mean appropriate for ku (log-normally distributed)
                agg_ku = np.exp(np.mean(np.log(ku_in_bin + 1e-10)))  # Add small value to avoid log(0)

            binned_ku.append(agg_ku)

    # Convert to arrays
    binned_psi = np.array(binned_psi)
    bin_weights = np.array(bin_weights, dtype=float)

    # Normalize weights to sum to original data size (optional, preserves scale)
    # bin_weights = bin_weights * len(psi_obs) / np.sum(bin_weights)

    # Build output dictionary
    result = {
        'psi': binned_psi,
        'weights': bin_weights
    }

    if theta_obs is not None:
        result['theta'] = np.array(binned_theta)

    if ku_obs is not None:
        result['ku'] = np.array(binned_ku)

    if return_metadata:
        metadata = {
            'n_bins_requested': n_bins,
            'n_bins_used': len(binned_psi),
            'n_original_points': len(psi_obs),
            'bin_method': bin_method,
            'bin_edges': bin_edges,
            'bin_counts': np.array(bin_counts),
            'bin_std_psi': np.array(bin_std_psi)
        }

        if bin_std_theta is not None:
            metadata['bin_std_theta'] = np.array(bin_std_theta)

        result['metadata'] = metadata

    # Issue warning if many bins are empty
    if len(binned_psi) < n_bins * 0.5:
        warnings.warn(
            f"Only {len(binned_psi)} of {n_bins} bins contain data. "
            f"Consider reducing n_bins or checking your data range."
        )

    return result


def compute_bin_weights(bin_counts, weight_method='proportional'):
    """
    Compute weights for binned data.

    Parameters:
    -----------
    bin_counts : array-like
        Number of original data points in each bin
    weight_method : str, default 'proportional'
        Method for computing weights:
        - 'proportional': Weight proportional to bin count (preserves distribution)
        - 'equal': All bins weighted equally (balances wet/dry importance)
        - 'sqrt': Weight proportional to sqrt(count) (intermediate option)
        - 'inverse': Weight inversely proportional to count (emphasizes rare data)

    Returns:
    --------
    array : Weights for each bin

    Examples:
    ---------
    >>> counts = np.array([50, 30, 20, 10, 5])
    >>> weights = compute_bin_weights(counts, weight_method='equal')
    >>> print(weights)  # All equal to 1.0
    """
    bin_counts = np.asarray(bin_counts, dtype=float)

    if weight_method == 'proportional':
        weights = bin_counts
    elif weight_method == 'equal':
        weights = np.ones_like(bin_counts)
    elif weight_method == 'sqrt':
        weights = np.sqrt(bin_counts)
    elif weight_method == 'inverse':
        weights = 1.0 / (bin_counts + 1e-10)  # Avoid division by zero
    else:
        raise ValueError(f"Unknown weight_method: {weight_method}")

    # Normalize to sum to total count (optional)
    # weights = weights * np.sum(bin_counts) / np.sum(weights)

    return weights


def analyze_data_distribution(psi_obs, n_bins=10):
    """
    Analyze the distribution of data points across logarithmic psi bins.

    Useful for diagnosing whether data binning would be beneficial.

    Parameters:
    -----------
    psi_obs : array-like
        Observed pressure head values
    n_bins : int, default 10
        Number of bins to use for analysis

    Returns:
    --------
    dict : Analysis results including:
        - 'bin_edges': Bin edges in log space
        - 'bin_counts': Number of points per bin
        - 'bin_centers': Center of each bin
        - 'imbalance_ratio': Ratio of max to min bin count
        - 'recommendation': Whether binning is recommended

    Examples:
    ---------
    >>> psi_obs = np.concatenate([np.linspace(10, 100, 100), np.linspace(1000, 15000, 10)])
    >>> analysis = analyze_data_distribution(psi_obs)
    >>> print(analysis['imbalance_ratio'])
    >>> print(analysis['recommendation'])
    """
    psi_obs = np.asarray(psi_obs)

    # Create bins
    log_psi_min = np.log10(psi_obs.min())
    log_psi_max = np.log10(psi_obs.max())
    log_bin_edges = np.linspace(log_psi_min, log_psi_max, n_bins + 1)
    bin_edges = 10 ** log_bin_edges

    # Count points per bin
    counts, _ = np.histogram(psi_obs, bins=bin_edges)

    # Bin centers (geometric mean of edges)
    bin_centers = np.sqrt(bin_edges[:-1] * bin_edges[1:])

    # Calculate imbalance
    non_empty = counts[counts > 0]
    if len(non_empty) > 0:
        imbalance_ratio = non_empty.max() / non_empty.min() if non_empty.min() > 0 else np.inf
    else:
        imbalance_ratio = 1.0

    # Recommendation
    if imbalance_ratio > 5:
        recommendation = "High imbalance detected - binning strongly recommended"
    elif imbalance_ratio > 2:
        recommendation = "Moderate imbalance - binning may improve fitting"
    else:
        recommendation = "Data well distributed - binning optional"

    return {
        'bin_edges': bin_edges,
        'bin_counts': counts,
        'bin_centers': bin_centers,
        'imbalance_ratio': imbalance_ratio,
        'n_empty_bins': np.sum(counts == 0),
        'recommendation': recommendation
    }
