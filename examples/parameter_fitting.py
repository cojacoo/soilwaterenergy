"""
Parameter fitting examples for the soilhydro package.

This script demonstrates how to fit soil hydraulic model parameters
to observed data using different optimization methods.
"""

import numpy as np
import matplotlib.pyplot as plt
import soilhydro as sh

def generate_synthetic_data():
    """Generate synthetic data for fitting examples."""
    # True parameters for synthetic data
    true_params = {
        'thr': 0.078,
        'ths': 0.43,
        'alpha': 0.036,
        'n': 1.56,
        'ks': 25.0
    }

    # Generate psi values
    psi_values = np.logspace(0.5, 3.5, 20)  # 3 to 3162 cm

    # Calculate corresponding theta values
    theta_true = sh.psi_to_theta(psi_values, model='vg', **true_params)

    # Add noise
    np.random.seed(42)  # For reproducible results
    theta_noise = theta_true + np.random.normal(0, 0.01, len(theta_true))
    theta_noise = np.clip(theta_noise, 0.05, 0.43)  # Keep within reasonable bounds

    # Generate ku data at fewer points (measurements are more expensive)
    psi_ku = np.logspace(0.5, 2.5, 8)
    ku_true = sh.psi_to_ku(psi_ku, model='vg', **true_params)
    ku_noise = ku_true * np.random.lognormal(0, 0.2, len(ku_true))

    return {
        'psi_theta': psi_values,
        'theta_obs': theta_noise,
        'psi_ku': psi_ku,
        'ku_obs': ku_noise,
        'true_params': true_params
    }

def basic_fitting_example():
    """Demonstrate basic parameter fitting."""
    print("=== Basic Parameter Fitting Example ===\n")

    # Generate synthetic data
    data = generate_synthetic_data()

    print("Fitting Van Genuchten parameters to retention curve data...")

    # Fit parameters using retention data only
    try:
        result = sh.fit_parameters(
            theta_obs=data['theta_obs'],
            psi_obs=data['psi_theta'],
            model='vg',
            method='differential_evolution',
            maxiter=500
        )

        print("Fitting completed!")
        print(f"Success: {result['success']}")
        print(f"R² = {result['r_squared']:.4f}")
        print(f"RMSE = {result['rmse']:.6f}")
        print()

        print("Parameter comparison:")
        print("Parameter | True    | Fitted  | Error")
        print("-" * 40)

        fitted_params = result['parameters']
        true_params = data['true_params']

        for param in ['thr', 'ths', 'alpha', 'n']:
            true_val = true_params[param]
            fitted_val = fitted_params.get(param, np.nan)
            error = abs(fitted_val - true_val) / true_val * 100
            print(f"{param:8s}  | {true_val:6.3f}  | {fitted_val:6.3f}  | {error:5.1f}%")

        print()

        # Plot results
        psi_plot = np.logspace(0.5, 3.5, 100)
        theta_true_plot = sh.psi_to_theta(psi_plot, model='vg', **true_params)
        theta_fitted_plot = sh.psi_to_theta(psi_plot, model='vg', **fitted_params)

        plt.figure(figsize=(10, 6))

        plt.subplot(1, 2, 1)
        plt.semilogx(psi_plot, theta_true_plot, 'k-', label='True', linewidth=2)
        plt.semilogx(psi_plot, theta_fitted_plot, 'b--', label='Fitted', linewidth=2)
        plt.semilogx(data['psi_theta'], data['theta_obs'], 'ro', label='Observed',
                    markersize=6, alpha=0.7)

        plt.xlabel('Matric Potential ψ [cm]')
        plt.ylabel('Water Content θ [-]')
        plt.title('Parameter Fitting Results')
        plt.grid(True, alpha=0.3)
        plt.legend()

        # Show residuals
        theta_pred = sh.psi_to_theta(data['psi_theta'], model='vg', **fitted_params)
        residuals = data['theta_obs'] - theta_pred

        plt.subplot(1, 2, 2)
        plt.semilogx(data['psi_theta'], residuals, 'bo', markersize=6)
        plt.axhline(y=0, color='k', linestyle='-', alpha=0.5)
        plt.xlabel('Matric Potential ψ [cm]')
        plt.ylabel('Residuals (Observed - Predicted)')
        plt.title('Fitting Residuals')
        plt.grid(True, alpha=0.3)

        plt.tight_layout()
        plt.savefig('parameter_fitting_results.png', dpi=150, bbox_inches='tight')
        plt.show()

        return fitted_params

    except Exception as e:
        print(f"Fitting failed: {e}")
        return None

def multi_objective_fitting():
    """Demonstrate fitting to multiple data types simultaneously."""
    print("=== Multi-Objective Fitting (θ and K data) ===\n")

    # Generate synthetic data
    data = generate_synthetic_data()

    print("Fitting to both retention and conductivity data...")

    # Convert ku data to theta-ku pairs for fitting
    theta_for_ku = sh.psi_to_theta(data['psi_ku'], model='vg', **data['true_params'])

    try:
        result = sh.fit_parameters(
            theta_obs=np.concatenate([data['theta_obs'], theta_for_ku]),
            psi_obs=np.concatenate([data['psi_theta'], data['ku_obs']]),  # Mixed input types
            model='vg',
            method='differential_evolution',
            weights={'theta': 1.0, 'ku': 0.5},  # Weight conductivity less
            maxiter=800
        )

        print("Multi-objective fitting completed!")
        print(f"Success: {result['success']}")
        print(f"R² = {result['r_squared']:.4f}")
        print(f"RMSE = {result['rmse']:.6f}")
        print()

        return result['parameters']

    except Exception as e:
        print(f"Multi-objective fitting failed: {e}")
        return None

def compare_optimization_methods():
    """Compare different optimization methods."""
    print("=== Optimization Method Comparison ===\n")

    # Generate synthetic data
    data = generate_synthetic_data()

    methods = ['differential_evolution', 'scipy_minimize', 'simulated_annealing']
    results = {}

    for method in methods:
        print(f"Testing {method}...")

        try:
            result = sh.fit_parameters(
                theta_obs=data['theta_obs'],
                psi_obs=data['psi_theta'],
                model='vg',
                method=method,
                maxiter=300
            )

            results[method] = result
            print(f"   R² = {result['r_squared']:.4f}, RMSE = {result['rmse']:.6f}")

        except Exception as e:
            print(f"   Failed: {e}")
            results[method] = None

    print()

    # Compare results
    if any(results.values()):
        print("Method comparison:")
        print("Method               | R²     | RMSE     | Success")
        print("-" * 50)

        for method, result in results.items():
            if result:
                print(f"{method:20s} | {result['r_squared']:6.4f} | "
                      f"{result['rmse']:8.6f} | {result['success']}")
            else:
                print(f"{method:20s} | Failed | Failed   | False")

    print()

def fixed_parameter_fitting():
    """Demonstrate fitting with some parameters fixed."""
    print("=== Fitting with Fixed Parameters ===\n")

    # Generate synthetic data
    data = generate_synthetic_data()

    print("Fitting with ths fixed to true value...")

    # Fix ths to true value, fit other parameters
    try:
        result = sh.fit_parameters(
            theta_obs=data['theta_obs'],
            psi_obs=data['psi_theta'],
            model='vg',
            method='differential_evolution',
            fix_params={'ths': data['true_params']['ths']},
            maxiter=400
        )

        print("Fixed parameter fitting completed!")
        print(f"R² = {result['r_squared']:.4f}")
        print()

        print("Parameter comparison (ths fixed):")
        print("Parameter | True    | Fitted  | Fixed?")
        print("-" * 40)

        fitted_params = result['parameters']
        true_params = data['true_params']

        for param in ['thr', 'ths', 'alpha', 'n']:
            true_val = true_params[param]
            fitted_val = fitted_params.get(param, np.nan)
            is_fixed = "Yes" if param == 'ths' else "No"
            print(f"{param:8s}  | {true_val:6.3f}  | {fitted_val:6.3f}  | {is_fixed}")

        print()

    except Exception as e:
        print(f"Fixed parameter fitting failed: {e}")

def uncertainty_analysis():
    """Demonstrate parameter uncertainty analysis through bootstrapping."""
    print("=== Parameter Uncertainty Analysis ===\n")

    # Generate synthetic data
    data = generate_synthetic_data()

    print("Performing bootstrap uncertainty analysis...")
    print("(This may take a moment...)")

    n_bootstrap = 20  # Reduced for demonstration
    bootstrap_params = []

    for i in range(n_bootstrap):
        # Resample data with replacement
        n_data = len(data['theta_obs'])
        indices = np.random.choice(n_data, n_data, replace=True)

        theta_boot = data['theta_obs'][indices]
        psi_boot = data['psi_theta'][indices]

        try:
            result = sh.fit_parameters(
                theta_obs=theta_boot,
                psi_obs=psi_boot,
                model='vg',
                method='differential_evolution',
                maxiter=200
            )

            if result['success']:
                bootstrap_params.append(result['parameters'])

        except:
            continue

    if bootstrap_params:
        print(f"Successful bootstrap runs: {len(bootstrap_params)}/{n_bootstrap}")
        print()

        # Calculate statistics
        param_names = ['thr', 'ths', 'alpha', 'n']
        param_stats = {}

        for param in param_names:
            values = [p[param] for p in bootstrap_params if param in p]
            if values:
                param_stats[param] = {
                    'mean': np.mean(values),
                    'std': np.std(values),
                    'min': np.min(values),
                    'max': np.max(values)
                }

        print("Parameter uncertainty (bootstrap statistics):")
        print("Parameter | Mean    | Std     | Min     | Max")
        print("-" * 50)

        for param in param_names:
            if param in param_stats:
                stats = param_stats[param]
                print(f"{param:8s}  | {stats['mean']:6.3f}  | {stats['std']:6.3f}  | "
                      f"{stats['min']:6.3f}  | {stats['max']:6.3f}")

        print()
    else:
        print("Bootstrap analysis failed - no successful fits")

if __name__ == "__main__":
    # Run all fitting examples
    print("Starting parameter fitting examples...\n")

    fitted_params = basic_fitting_example()

    if fitted_params:
        multi_objective_fitting()
        compare_optimization_methods()
        fixed_parameter_fitting()
        uncertainty_analysis()

    print("=== Parameter fitting examples completed! ===")