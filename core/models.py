"""
Backend implementations of all soil hydraulic models.

This module contains function-based implementations of various soil hydraulic
models including Van Genuchten, Kosugi, PDI variants, and bimodal versions.
"""

import numpy as np
from scipy.special import erf, erfc, erfcinv
from ..physical.properties import (
    water_viscosity, water_density, surface_tension,
    vapor_conductivity, film_conductivity_factor, beta_factor
)
from .results import HydraulicResult, create_simple_result, create_pdi_result

# Suppress numpy warnings for cleaner output
np.seterr(all='ignore')

class ModelFunctions:
    """Base class for model function collections."""
    pass

class VanGenuchtenFunctions(ModelFunctions):
    """Standard Van Genuchten model functions."""

    @staticmethod
    def theta_from_psi(psi, temperature, thr, ths, alpha, n, m=None, **kwargs):
        """Calculate theta from psi using Van Genuchten equation."""
        if m is None:
            m = 1.0 - 1.0 / n

        psi = np.atleast_1d(psi)
        se = (1.0 + (alpha * np.abs(psi))**n)**(-m)
        theta = thr + (ths - thr) * se
        return theta.item() if theta.size == 1 else theta

    @staticmethod
    def psi_from_theta(theta, temperature, thr, ths, alpha, n, m=None, **kwargs):
        """Calculate psi from theta using Van Genuchten equation."""
        if m is None:
            m = 1.0 - 1.0 / n

        theta = np.atleast_1d(theta)
        se = (theta - thr) / (ths - thr)

        # Handle boundary conditions
        se = np.clip(se, 1e-6, 1.0 - 1e-6)

        psi = (1.0 / alpha) * ((se**(-1.0/m) - 1.0)**(1.0/n))
        return psi.item() if psi.size == 1 else psi

    @staticmethod
    def ku_from_psi(psi, temperature, thr, ths, alpha, n, ks, l=0.5, m=None, **kwargs):
        """Calculate ku from psi using Mualem-Van Genuchten equation."""
        if m is None:
            m = 1.0 - 1.0 / n

        psi = np.atleast_1d(psi)
        se = (1.0 + (alpha * np.abs(psi))**n)**(-m)
        ku = ks * se**l * (1.0 - (1.0 - se**(1.0/m))**m)**2.0
        return ku.item() if ku.size == 1 else ku

    @staticmethod
    def ku_from_theta(theta, temperature, thr, ths, alpha, n, ks, l=0.5, m=None, **kwargs):
        """Calculate ku from theta using Mualem-Van Genuchten equation."""
        if m is None:
            m = 1.0 - 1.0 / n

        theta = np.atleast_1d(theta)
        se = (theta - thr) / (ths - thr)
        se = np.clip(se, 1e-6, 1.0 - 1e-6)

        ku = ks * se**l * (1.0 - (1.0 - se**(1.0/m))**m)**2.0
        return ku.item() if ku.size == 1 else ku

    @staticmethod
    def capacity(psi, temperature, thr, ths, alpha, n, m=None, **kwargs):
        """Calculate water capacity (dtheta/dpsi)."""
        if m is None:
            m = 1.0 - 1.0 / n

        psi = np.atleast_1d(psi)
        av = alpha * np.abs(psi)
        capacity = -(ths - thr) * n * m * alpha**n * np.abs(psi)**(n-1.0) * \
                   (1.0 + av**n)**(-m - 1.0)
        return capacity.item() if capacity.size == 1 else capacity

class KosugiFunctions(ModelFunctions):
    """Kosugi (lognormal) model functions."""

    @staticmethod
    def theta_from_psi(psi, temperature, thr, ths, hm, sigma, **kwargs):
        """Calculate theta from psi using Kosugi equation."""
        psi = np.atleast_1d(psi)
        se = 0.5 * erfc(np.log(psi / hm) / (np.sqrt(2.0) * sigma))
        theta = thr + (ths - thr) * se
        return theta.item() if theta.size == 1 else theta

    @staticmethod
    def psi_from_theta(theta, temperature, thr, ths, hm, sigma, **kwargs):
        """Calculate psi from theta using Kosugi equation."""
        theta = np.atleast_1d(theta)
        se = (theta - thr) / (ths - thr)
        se = np.clip(se, 1e-6, 1.0 - 1e-6)

        psi = hm * np.exp(np.sqrt(2.0) * sigma * erfcinv(2.0 * se))
        return psi.item() if psi.size == 1 else psi

    @staticmethod
    def ku_from_psi(psi, temperature, thr, ths, hm, sigma, ks, l=0.5, **kwargs):
        """Calculate ku from psi using Kosugi-Mualem equation."""
        psi = np.atleast_1d(psi)
        se = 0.5 * erfc(np.log(psi / hm) / (np.sqrt(2.0) * sigma))

        # Mualem integral for Kosugi
        F = -0.5 * np.exp(0.5 * sigma**2.0) / hm * \
            erf(erfcinv(2.0 * se) + sigma / np.sqrt(2.0))
        F0 = 0.0  # F at se=0

        mua = (F - F0) / (0.0 - F0) if F0 != 0 else F
        ku = ks * se**l * mua**2.0
        return ku.item() if ku.size == 1 else ku

    @staticmethod
    def capacity(psi, temperature, thr, ths, hm, sigma, **kwargs):
        """Calculate water capacity for Kosugi model."""
        psi = np.atleast_1d(psi)
        earg = -(np.log(psi / hm))**2.0 / (2.0 * sigma**2.0)
        capacity = -(ths - thr) / (np.sqrt(2.0 * np.pi) * sigma * psi) * np.exp(earg)
        return capacity.item() if capacity.size == 1 else capacity

class PDIVanGenuchtenFunctions(ModelFunctions):
    """PDI Van Genuchten model functions with extended range."""

    @staticmethod
    def theta_from_psi(psi, temperature, thr, ths, alpha, n, h0, m=None, **kwargs):
        """Calculate theta from psi using PDI-VG equation with component breakdown."""
        if m is None:
            m = 1.0 - 1.0 / n

        psi = np.atleast_1d(psi)

        # Capillary saturation
        gam = (1.0 + (alpha * psi)**n)**(-m)
        gam0 = (1.0 + (alpha * h0)**n)**(-m)
        sc = (gam - gam0) / (1.0 - gam0)
        sc = np.maximum(sc, 0.0)

        # Non-capillary saturation
        ha = PDIVanGenuchtenFunctions._calculate_ha(alpha, n, m, gam0)
        B = 0.2 * np.log(10.0)
        snc = (np.log(h0 / psi) - B * np.log(1.0 + (ha / psi)**(1.0/B))) / np.log(h0 / ha)
        snc = np.clip(snc, 0.0, 1.0)

        # Component water contents
        theta_capillary = (ths - thr) * sc
        theta_film = thr * snc
        theta_total = theta_capillary + theta_film

        # Create structured result with components
        components = {
            'capillary': theta_capillary.item() if theta_capillary.size == 1 else theta_capillary,
            'film': theta_film.item() if theta_film.size == 1 else theta_film,
            'vapor': 0.0  # Vapor phase doesn't contribute to liquid water content
        }

        return create_pdi_result(
            total_value=theta_total,
            components=components,
            temperature=temperature,
            calculation_type='theta',
            model='pdi_vg'
        )

    @staticmethod
    def ku_from_psi(psi, temperature, thr, ths, alpha, n, h0, ks=None, taus=0.062,
                   tautort=0.5, hclip=6.0, af=1.5, optkc='taus', optknc='pred',
                   lvap=True, m=None, **kwargs):
        """Calculate ku from psi using PDI-VG equation with full component breakdown."""
        if m is None:
            m = 1.0 - 1.0 / n

        psi = np.atleast_1d(psi)

        # Capillary components
        gam = (1.0 + (alpha * psi)**n)**(-m)
        gam0 = (1.0 + (alpha * h0)**n)**(-m)
        sc = (gam - gam0) / (1.0 - gam0)
        sc = np.maximum(sc, 1e-16)

        # Capillary conductivity
        ha = PDIVanGenuchtenFunctions._calculate_ha(alpha, n, m, gam0)
        F0 = PDIVanGenuchtenFunctions._F_vg(alpha, m, gam0)

        if hclip > 0:
            gamclip = (1.0 + (alpha * hclip)**n)**(-m)
            Fclip = PDIVanGenuchtenFunctions._F_vg(alpha, m, gamclip)
            ix = psi > hclip
            ixc = psi <= hclip

            mua = np.zeros_like(psi)
            mua[ix] = PDIVanGenuchtenFunctions._F_vg(alpha, m, gam[ix]) - F0
            mua[ixc] = (gam[ixc] - gamclip) / hclip + Fclip - F0

            if optkc == 'taus':
                bet = beta_factor(temperature)
                mua = mua / (1.0 - gam0)
                kc = bet * taus * sc**tautort * ((ths - thr) * mua)**2.0
            else:  # ksc
                den = Fclip + (1.0 - gamclip) / hclip - F0
                mua = mua / den
                kc = taus * sc**tautort * mua**2.0
        else:
            Fg = PDIVanGenuchtenFunctions._F_vg(alpha, m, gam)
            if optkc == 'taus':
                mua = (Fg - F0) / (1.0 - gam0)
                bet = beta_factor(temperature)
                kc = bet * taus * sc**tautort * ((ths - thr) * mua)**2.0
            else:
                mua = (Fg - F0) / (0.0 - F0)  # F at gam=1 is 0
                kc = taus * sc**tautort * mua**2.0

        # Non-capillary (film) conductivity
        B = 0.2 * np.log(10.0)
        snc = (np.log(h0 / psi) - B * np.log(1.0 + (ha / psi)**(1.0/B))) / np.log(h0 / ha)
        snc = np.clip(snc, 0.0, 1.0)

        if optknc == 'pred':
            cf = film_conductivity_factor(temperature)
            hm = 1e5
            gam_m = (1.0 + (alpha * hm)**n)**(-m)
            scm = (gam_m - gam0) / (1.0 - gam0)
            sncm = (np.log(h0 / hm) - B * np.log(1.0 + (ha / hm)**(1.0/B))) / np.log(h0 / ha)
            wcm = (ths - thr) * scm + thr * sncm
            knc = cf * wcm * (ha / h0)**(-af) * (h0 / ha)**(-af * (1 - snc))
        else:
            knc = kwargs.get('cfilm', 1.0) * (ha / h0)**(-af) * (h0 / ha)**(-af * (1 - snc))

        # Vapor conductivity
        kv = np.zeros_like(psi)
        if lvap:
            # Calculate current water content for vapor conductivity
            theta_current = (ths - thr) * sc + thr * snc
            kv = vapor_conductivity(theta_current, ths, psi, temperature)

        # Total conductivity
        ku_total = kc + knc + kv

        # Create structured result with components
        components = {
            'capillary': kc.item() if kc.size == 1 else kc,
            'film': knc.item() if knc.size == 1 else knc,
            'vapor': kv.item() if kv.size == 1 else kv
        }

        return create_pdi_result(
            total_value=ku_total,
            components=components,
            temperature=temperature,
            calculation_type='ku',
            model='pdi_vg'
        )

    @staticmethod
    def ku_from_theta(theta, temperature, thr, ths, alpha, n, h0, **kwargs):
        """Calculate ku from theta using PDI-VG equation with component breakdown."""
        # First convert theta to psi, then use ku_from_psi
        from .conversions import SoilHydraulicConverter
        converter = SoilHydraulicConverter()

        # This is a temporary workaround - ideally we'd implement direct theta->ku
        # but for now we use the theta->psi->ku path to avoid duplication
        psi_result = PDIVanGenuchtenFunctions.psi_from_theta(theta, temperature, thr, ths, alpha, n, h0, **kwargs)
        if isinstance(psi_result, HydraulicResult):
            psi = psi_result.value
        else:
            psi = psi_result

        return PDIVanGenuchtenFunctions.ku_from_psi(psi, temperature, thr, ths, alpha, n, h0, **kwargs)

    @staticmethod
    def psi_from_theta(theta, temperature, thr, ths, alpha, n, h0, m=None, **kwargs):
        """Calculate psi from theta using PDI-VG equation."""
        if m is None:
            m = 1.0 - 1.0 / n

        # This requires iterative solution since PDI theta(psi) is not easily invertible
        # For now, return a simple result - this should be implemented properly
        from scipy.optimize import fsolve

        def objective(log_psi):
            psi = 10**log_psi
            theta_result = PDIVanGenuchtenFunctions.theta_from_psi(psi, temperature, thr, ths, alpha, n, h0, m=m, **kwargs)
            if isinstance(theta_result, HydraulicResult):
                theta_pred = theta_result.value
            else:
                theta_pred = theta_result
            return theta_pred - theta

        theta = np.atleast_1d(theta)
        psi_results = np.zeros_like(theta)

        for i, th in enumerate(theta):
            try:
                log_psi = fsolve(objective, 2.0)[0]
                psi_results[i] = 10**log_psi
            except:
                psi_results[i] = np.nan

        return create_simple_result(psi_results, calculation_type='psi', model='pdi_vg')

    @staticmethod
    def _calculate_ha(alpha, n, m, gam0):
        """Calculate air-entry pressure for PDI model."""
        sc = 0.75
        gam = sc * (1.0 - gam0) + gam0
        return (1.0 / alpha) * ((gam**(-1.0/m) - 1.0)**(1.0/n))

    @staticmethod
    def _F_vg(alpha, m, gam):
        """Calculate Mualem integral for Van Genuchten."""
        return -alpha * (1.0 - gam**(1.0/m))**m


class BimodalPDIVanGenuchtenFunctions(ModelFunctions):
    """Bimodal PDI Van Genuchten model for dual-porosity structured soils.

    This model represents soils with two distinct pore systems:
    - Macro pores (system 1): larger pores, typically structural
    - Matrix pores (system 2): smaller pores, typically textural

    The water retention is a weighted sum of two van Genuchten functions,
    extended with PDI non-capillary component for the full moisture range.

    References:
        Durner (1994): Bimodal water retention concept
        Peters et al. (2024): PDI model system
    """

    @staticmethod
    def theta_from_psi(psi, temperature, thr, ths, alpha1, n1, w2, alpha2, n2, h0,
                       m1=None, m2=None, **kwargs):
        """Calculate water content from matric potential for bimodal PDI-VG.

        Parameters:
        -----------
        psi : float or array_like
            Matric potential [cm]
        temperature : float
            Temperature [°C]
        thr : float
            Residual water content (max non-capillary) [-]
        ths : float
            Saturated water content [-]
        alpha1 : float
            van Genuchten alpha for macro pores [1/cm]
        n1 : float
            van Genuchten n for macro pores [-]
        w2 : float
            Weight of matrix pore system (0 < w2 < 1) [-]
        alpha2 : float
            van Genuchten alpha for matrix pores [1/cm]
        n2 : float
            van Genuchten n for matrix pores [-]
        h0 : float
            Transition to oven dryness [cm], typically 1e6
        m1, m2 : float, optional
            van Genuchten m parameters, default: 1-1/n

        Returns:
        --------
        HydraulicResult with component breakdown
        """
        # Calculate m parameters if not provided
        if m1 is None:
            m1 = 1.0 - 1.0 / n1
        if m2 is None:
            m2 = 1.0 - 1.0 / n2

        w1 = 1.0 - w2  # Weight of macro pore system

        psi = np.atleast_1d(psi)

        # Bimodal capillary saturation (weighted sum)
        g1 = (1.0 + (alpha1 * psi)**n1)**(-m1)  # Macro pores
        g2 = (1.0 + (alpha2 * psi)**n2)**(-m2)  # Matrix pores
        gam = w1 * g1 + w2 * g2  # Combined

        # Evaluate at h0 for scaling
        g10 = (1.0 + (alpha1 * h0)**n1)**(-m1)
        g20 = (1.0 + (alpha2 * h0)**n2)**(-m2)
        gam0 = w1 * g10 + w2 * g20

        # Scaled capillary saturation
        sc = (gam - gam0) / (1.0 - gam0)
        sc = np.maximum(sc, 0.0)

        # Calculate ha (air entry for non-capillary regime)
        ha = BimodalPDIVanGenuchtenFunctions._calculate_ha_bimodal(
            alpha1, alpha2, n1, n2, m1, m2, w1, w2, gam0
        )

        # Non-capillary saturation (PDI component)
        B = 0.2 * np.log(10.0)
        snc = (np.log(h0 / psi) - B * np.log(1.0 + (ha / psi)**(1.0/B))) / np.log(h0 / ha)
        snc = np.clip(snc, 0.0, 1.0)

        # Component water contents
        theta_capillary = (ths - thr) * sc
        theta_film = thr * snc
        theta_total = theta_capillary + theta_film

        # Create structured result
        components = {
            'capillary': theta_capillary.item() if theta_capillary.size == 1 else theta_capillary,
            'film': theta_film.item() if theta_film.size == 1 else theta_film,
            'vapor': 0.0,
            'macro_pores': (ths - thr) * w1 * (g1 - g10) / (1.0 - gam0),  # Contribution from system 1
            'matrix_pores': (ths - thr) * w2 * (g2 - g20) / (1.0 - gam0)  # Contribution from system 2
        }

        return create_pdi_result(
            total_value=theta_total,
            components=components,
            temperature=temperature,
            calculation_type='theta',
            model='bimodal_pdi_vg'
        )

    @staticmethod
    def ku_from_psi(psi, temperature, thr, ths, alpha1, n1, w2, alpha2, n2, h0,
                   taus=0.095, tautort=0.5, hclip=6.0, af=1.5,
                   optkc='taus', optknc='pred', lvap=True, m1=None, m2=None, **kwargs):
        """Calculate hydraulic conductivity from matric potential for bimodal PDI-VG.

        Parameters:
        -----------
        (same as theta_from_psi, plus:)
        taus : float
            Saturated tortuosity parameter [-], default 0.095 for bimodal
        tautort : float
            Tortuosity exponent [-]
        hclip : float
            Maximum pore size constraint [cm]
        af : float
            Film flow exponent [-]
        optkc : str
            Capillary conductivity option: 'taus' or 'ksc'
        optknc : str
            Non-capillary conductivity option: 'pred' or 'cfilm'
        lvap : bool
            Include vapor conductivity

        Returns:
        --------
        HydraulicResult with full component breakdown
        """
        # Calculate m parameters
        if m1 is None:
            m1 = 1.0 - 1.0 / n1
        if m2 is None:
            m2 = 1.0 - 1.0 / n2

        w1 = 1.0 - w2

        psi = np.atleast_1d(psi)

        # Bimodal capillary saturation
        g1 = (1.0 + (alpha1 * psi)**n1)**(-m1)
        g2 = (1.0 + (alpha2 * psi)**n2)**(-m2)
        gam = w1 * g1 + w2 * g2

        g10 = (1.0 + (alpha1 * h0)**n1)**(-m1)
        g20 = (1.0 + (alpha2 * h0)**n2)**(-m2)
        gam0 = w1 * g10 + w2 * g20

        sc = (gam - gam0) / (1.0 - gam0)
        sc = np.maximum(sc, 1e-16)

        # Calculate ha
        ha = BimodalPDIVanGenuchtenFunctions._calculate_ha_bimodal(
            alpha1, alpha2, n1, n2, m1, m2, w1, w2, gam0
        )

        # Capillary conductivity using bimodal Mualem integral
        F0 = BimodalPDIVanGenuchtenFunctions._F_vg_bimodal(
            w1, alpha1, m1, w2, alpha2, m2, g10, g20
        )

        if hclip > 0:
            gc1 = (1.0 + (alpha1 * hclip)**n1)**(-m1)
            gc2 = (1.0 + (alpha2 * hclip)**n2)**(-m2)
            gamclip = w1 * gc1 + w2 * gc2
            Fclip = BimodalPDIVanGenuchtenFunctions._F_vg_bimodal(
                w1, alpha1, m1, w2, alpha2, m2, gc1, gc2
            )

            ix = psi > hclip
            ixc = psi <= hclip

            mua = np.zeros_like(psi)
            mua[ix] = BimodalPDIVanGenuchtenFunctions._F_vg_bimodal(
                w1, alpha1, m1, w2, alpha2, m2, g1[ix], g2[ix]
            ) - F0
            mua[ixc] = (gam[ixc] - gamclip) / hclip + Fclip - F0

            if optkc == 'taus':
                bet = beta_factor(temperature)
                mua = mua / (1.0 - gam0)
                kc = bet * taus * sc**tautort * ((ths - thr) * mua)**2.0
            else:
                den = Fclip + (1.0 - gamclip) / hclip - F0
                mua = mua / den
                kc = taus * sc**tautort * mua**2.0
        else:
            Fg = BimodalPDIVanGenuchtenFunctions._F_vg_bimodal(
                w1, alpha1, m1, w2, alpha2, m2, g1, g2
            )
            if optkc == 'taus':
                mua = (Fg - F0) / (1.0 - gam0)
                bet = beta_factor(temperature)
                kc = bet * taus * sc**tautort * ((ths - thr) * mua)**2.0
            else:
                F1 = BimodalPDIVanGenuchtenFunctions._F_vg_bimodal(
                    w1, alpha1, m1, w2, alpha2, m2, 1.0, 1.0
                )
                mua = (Fg - F0) / (F1 - F0)
                kc = taus * sc**tautort * mua**2.0

        # Non-capillary (film) conductivity
        B = 0.2 * np.log(10.0)
        snc = (np.log(h0 / psi) - B * np.log(1.0 + (ha / psi)**(1.0/B))) / np.log(h0 / ha)
        snc = np.clip(snc, 0.0, 1.0)

        if optknc == 'pred':
            cf = film_conductivity_factor(temperature)
            hm = 1e5
            gamm1 = (1.0 + (alpha1 * hm)**n1)**(-m1)
            gamm2 = (1.0 + (alpha2 * hm)**n2)**(-m2)
            gam_m = w1 * gamm1 + w2 * gamm2
            scm = (gam_m - gam0) / (1.0 - gam0)
            sncm = (np.log(h0 / hm) - B * np.log(1.0 + (ha / hm)**(1.0/B))) / np.log(h0 / ha)
            wcm = (ths - thr) * scm + thr * sncm
            knc = cf * wcm * (ha / h0)**(-af) * (h0 / ha)**(-af * (1 - snc))
        else:
            cfilm = kwargs.get('cfilm', 1.0)
            knc = cfilm * (ha / h0)**(-af) * (h0 / ha)**(-af * (1 - snc))

        # Vapor conductivity
        kv = np.zeros_like(psi)
        if lvap:
            theta_current = (ths - thr) * sc + thr * snc
            kv = vapor_conductivity(theta_current, ths, psi, temperature)

        # Total conductivity
        ku_total = kc + knc + kv

        # Create structured result
        components = {
            'capillary': kc.item() if kc.size == 1 else kc,
            'film': knc.item() if knc.size == 1 else knc,
            'vapor': kv.item() if kv.size == 1 else kv
        }

        return create_pdi_result(
            total_value=ku_total,
            components=components,
            temperature=temperature,
            calculation_type='ku',
            model='bimodal_pdi_vg'
        )

    @staticmethod
    def ku_from_theta(theta, temperature, thr, ths, alpha1, n1, w2, alpha2, n2, h0, **kwargs):
        """Calculate ku from theta for bimodal PDI-VG (via theta->psi->ku)."""
        from scipy.optimize import fsolve

        def objective(log_psi, th):
            psi = 10**log_psi
            theta_result = BimodalPDIVanGenuchtenFunctions.theta_from_psi(
                psi, temperature, thr, ths, alpha1, n1, w2, alpha2, n2, h0, **kwargs
            )
            if isinstance(theta_result, HydraulicResult):
                theta_pred = theta_result.value
            else:
                theta_pred = theta_result
            return theta_pred - th

        theta = np.atleast_1d(theta)
        ku_results = []

        for th in theta:
            try:
                log_psi = fsolve(objective, 2.0, args=(th,))[0]
                psi = 10**log_psi
                ku_result = BimodalPDIVanGenuchtenFunctions.ku_from_psi(
                    psi, temperature, thr, ths, alpha1, n1, w2, alpha2, n2, h0, **kwargs
                )
                ku_results.append(ku_result.value if isinstance(ku_result, HydraulicResult) else ku_result)
            except:
                ku_results.append(np.nan)

        ku_array = np.array(ku_results)
        return ku_array.item() if ku_array.size == 1 else ku_array

    @staticmethod
    def psi_from_theta(theta, temperature, thr, ths, alpha1, n1, w2, alpha2, n2, h0,
                      m1=None, m2=None, **kwargs):
        """Calculate psi from theta for bimodal PDI-VG (iterative solution)."""
        from scipy.optimize import fsolve

        def objective(log_psi, th):
            psi = 10**log_psi
            theta_result = BimodalPDIVanGenuchtenFunctions.theta_from_psi(
                psi, temperature, thr, ths, alpha1, n1, w2, alpha2, n2, h0, m1, m2, **kwargs
            )
            if isinstance(theta_result, HydraulicResult):
                theta_pred = theta_result.value
            else:
                theta_pred = theta_result
            return theta_pred - th

        theta = np.atleast_1d(theta)
        psi_results = np.zeros_like(theta)

        for i, th in enumerate(theta):
            try:
                log_psi = fsolve(objective, 2.0, args=(th,))[0]
                psi_results[i] = 10**log_psi
            except:
                psi_results[i] = np.nan

        return create_simple_result(psi_results, calculation_type='psi', model='bimodal_pdi_vg')

    @staticmethod
    def capacity(psi, temperature, thr, ths, alpha1, n1, w2, alpha2, n2, h0,
                m1=None, m2=None, **kwargs):
        """Calculate water capacity for bimodal PDI-VG."""
        if m1 is None:
            m1 = 1.0 - 1.0 / n1
        if m2 is None:
            m2 = 1.0 - 1.0 / n2

        w1 = 1.0 - w2

        psi = np.atleast_1d(psi)

        # Derivatives of capillary saturation functions
        dgdh1 = alpha1 * n1 * m1 * (alpha1 * psi)**(n1-1) * (1 + (alpha1 * psi)**n1)**(-m1-1)
        dgdh2 = alpha2 * n2 * m2 * (alpha2 * psi)**(n2-1) * (1 + (alpha2 * psi)**n2)**(-m2-1)
        dgdh = w1 * dgdh1 + w2 * dgdh2

        g10 = (1.0 + (alpha1 * h0)**n1)**(-m1)
        g20 = (1.0 + (alpha2 * h0)**n2)**(-m2)
        gam0 = w1 * g10 + w2 * g20

        # Non-capillary derivative
        ha = BimodalPDIVanGenuchtenFunctions._calculate_ha_bimodal(
            alpha1, alpha2, n1, n2, m1, m2, w1, w2, gam0
        )
        B = 0.2 * np.log(10.0)
        dxdh = 1.0 / (np.log(h0 / ha) * psi) * (1.0 + (ha / psi)**(1.0/B))**(-1.0)

        # Total capacity
        capacity = (ths - thr) * dgdh / (1.0 - gam0) + thr * dxdh

        return capacity.item() if capacity.size == 1 else capacity

    @staticmethod
    def _calculate_ha_bimodal(alpha1, alpha2, n1, n2, m1, m2, w1, w2, gam0):
        """Calculate air-entry pressure for bimodal PDI model.

        Uses Newton's method to find ha where combined saturation = 0.75.
        """
        from scipy.optimize import newton

        sc = 0.75
        gc = sc * (1.0 - gam0) + gam0  # Critical saturation value

        def residual(log_h):
            h = 10**log_h
            g1 = (1.0 + (alpha1 * h)**n1)**(-m1)
            g2 = (1.0 + (alpha2 * h)**n2)**(-m2)
            return w1 * g1 + w2 * g2 - gc

        # Initial guesses based on individual alpha values
        x0 = -np.log10(alpha1)
        x1 = -np.log10(alpha2)

        try:
            pfa = newton(residual, x0=x0, x1=x1, tol=1e-6, maxiter=50)
            return 10**pfa
        except:
            # Fallback: use weighted harmonic mean of individual ha values
            ha1 = (1.0 / alpha1) * ((gc**(-1.0/m1) - 1.0)**(1.0/n1))
            ha2 = (1.0 / alpha2) * ((gc**(-1.0/m2) - 1.0)**(1.0/n2))
            return 1.0 / (w1/ha1 + w2/ha2)

    @staticmethod
    def _F_vg_bimodal(w1, alpha1, m1, w2, alpha2, m2, gam1, gam2):
        """Calculate bimodal Mualem integral (weighted sum)."""
        F1 = -alpha1 * (1.0 - gam1**(1.0/m1))**m1
        F2 = -alpha2 * (1.0 - gam2**(1.0/m2))**m2
        return w1 * F1 + w2 * F2


class BimodalPDIKosugiFunctions(ModelFunctions):
    """Bimodal PDI Kosugi model for dual-porosity structured soils.

    This model represents soils with two distinct pore systems using
    lognormal pore size distributions:
    - Macro pores (system 1): larger pores, characterized by hm1, sigma1
    - Matrix pores (system 2): smaller pores, characterized by hm2, sigma2

    The Kosugi model assumes lognormal pore size distribution and uses
    complementary error function for saturation calculation.

    Combined with PDI framework to extend to full moisture range including
    non-capillary (film + vapor) transport.
    """

    @staticmethod
    def _se_kos(hm, sigma, h):
        """Kosugi saturation function.

        Parameters:
        -----------
        hm : float
            Median pressure head [cm]
        sigma : float
            Standard deviation of log-transformed pore size [-]
        h : float or array
            Pressure head [cm]

        Returns:
        --------
        float or array : Effective saturation [-]
        """
        return 0.5 * erfc(np.log(h / hm) / (np.sqrt(2.0) * sigma))

    @staticmethod
    def _dgdh_kos(hm, sigma, h):
        """Derivative of Kosugi saturation with respect to h.

        Parameters:
        -----------
        hm : float
            Median pressure head [cm]
        sigma : float
            Standard deviation [-]
        h : float or array
            Pressure head [cm]

        Returns:
        --------
        float or array : dg/dh [1/cm]
        """
        earg = -(np.log(h / hm))**2.0 / (2.0 * sigma**2.0)
        return 1.0 / (np.sqrt(2.0 * np.pi) * sigma * h) * np.exp(earg)

    @staticmethod
    def _F_kos_bimodal(w1, hm1, sigma1, w2, hm2, sigma2, gam1, gam2):
        """Calculate bimodal Kosugi Mualem integral (weighted sum).

        Parameters:
        -----------
        w1, w2 : float
            Weights of pore systems [-]
        hm1, hm2 : float
            Median pressure heads [cm]
        sigma1, sigma2 : float
            Standard deviations [-]
        gam1, gam2 : float or array
            Effective saturations for each pore system [-]

        Returns:
        --------
        float or array : Mualem integral value
        """
        F1 = -0.5 * np.exp(0.5 * sigma1**2.0) / hm1 * \
             erf(erfcinv(2.0 * gam1) + sigma1 / np.sqrt(2.0))
        F2 = -0.5 * np.exp(0.5 * sigma2**2.0) / hm2 * \
             erf(erfcinv(2.0 * gam2) + sigma2 / np.sqrt(2.0))
        return w1 * F1 + w2 * F2

    @staticmethod
    def _calculate_ha_bimodal(hm1, hm2, sigma1, sigma2, w1, w2, gam0):
        """Calculate air-entry pressure head ha for bimodal case.

        Uses Newton's method to find ha where combined saturation = 0.75.
        Falls back to weighted geometric mean if Newton's method fails.

        Parameters:
        -----------
        hm1, hm2 : float
            Median pressure heads [cm]
        sigma1, sigma2 : float
            Standard deviations [-]
        w1, w2 : float
            Weights of pore systems [-]
        gam0 : float
            Combined saturation at h0 [-]

        Returns:
        --------
        float : Air-entry pressure ha [cm]
        """
        sc = 0.75
        gc = sc * (1.0 - gam0) + gam0

        def residual(logh):
            """Residual function: combined saturation - target."""
            h = 10.0**logh
            g1 = BimodalPDIKosugiFunctions._se_kos(hm1, sigma1, h)
            g2 = BimodalPDIKosugiFunctions._se_kos(hm2, sigma2, h)
            return w1 * g1 + w2 * g2 - gc

        # Initial guesses based on median pressure heads
        x0 = np.log10(hm1)
        x1 = np.log10(hm2)

        try:
            # Use Newton's method (secant variant)
            from scipy.optimize import newton
            pfa = newton(residual, x0=x0, x1=x1, tol=1e-6, maxiter=50, rtol=1e-6)
            ha = 10.0**pfa
        except:
            # Fallback to weighted geometric mean
            ha = (hm1**w1) * (hm2**w2)

        return ha

    @staticmethod
    def theta_from_psi(psi, temperature, thr, ths, hm1, sigma1, w2, hm2, sigma2, h0, **kwargs):
        """Convert matric potential to water content for bimodal PDI Kosugi.

        Parameters:
        -----------
        psi : float or array_like
            Matric potential (positive) [cm]
        temperature : float
            Temperature [°C]
        thr : float
            Residual water content [-]
        ths : float
            Saturated water content [-]
        hm1 : float
            Median pressure head for macro pores [cm]
        sigma1 : float
            Standard deviation for macro pores [-]
        w2 : float
            Weight of matrix pore system [-]
        hm2 : float
            Median pressure head for matrix pores [cm]
        sigma2 : float
            Standard deviation for matrix pores [-]
        h0 : float
            Transition point between capillary and non-capillary [cm]
        **kwargs : dict
            Additional parameters (ignored)

        Returns:
        --------
        HydraulicResult : Contains theta and component breakdown
        """
        psi = np.atleast_1d(psi)
        w1 = 1.0 - w2

        # Capillary saturation (bimodal)
        g1 = BimodalPDIKosugiFunctions._se_kos(hm1, sigma1, psi)
        g2 = BimodalPDIKosugiFunctions._se_kos(hm2, sigma2, psi)
        gam = w1 * g1 + w2 * g2

        # Saturation at h0
        g10 = BimodalPDIKosugiFunctions._se_kos(hm1, sigma1, h0)
        g20 = BimodalPDIKosugiFunctions._se_kos(hm2, sigma2, h0)
        gam0 = w1 * g10 + w2 * g20

        # Capillary saturation (normalized)
        sc = (gam - gam0) / (1.0 - gam0)
        sc = np.maximum(sc, 0.0)

        # Non-capillary saturation
        ha = BimodalPDIKosugiFunctions._calculate_ha_bimodal(hm1, hm2, sigma1, sigma2, w1, w2, gam0)
        B = 0.2 * np.log(10)
        snc = _sncfun(psi, h0, ha, B)

        # Total water content
        theta_cap = (ths - thr) * sc
        theta_nc = thr * snc
        theta = theta_cap + theta_nc

        # Component breakdown
        components = {
            'theta': {
                'capillary': theta_cap,
                'film': theta_nc,  # Non-capillary is mainly film flow
                'macro_pores': (ths - thr) * w1 * (g1 - g10) / (1.0 - gam0),
                'matrix_pores': (ths - thr) * w2 * (g2 - g20) / (1.0 - gam0)
            }
        }

        return HydraulicResult(theta=np.squeeze(theta), components=components)

    @staticmethod
    def ku_from_psi(psi, temperature, thr, ths, hm1, sigma1, w2, hm2, sigma2, h0,
                    taus=0.095, tautort=0.5, hclip=6.0, af=1.5,
                    optkc='taus', optknc='pred', lvap=True, **kwargs):
        """Convert matric potential to hydraulic conductivity for bimodal PDI Kosugi.

        Parameters:
        -----------
        psi : float or array_like
            Matric potential [cm]
        temperature : float
            Temperature [°C]
        thr, ths : float
            Residual and saturated water content [-]
        hm1, sigma1 : float
            Median pressure head and std dev for macro pores [cm, -]
        w2 : float
            Weight of matrix pore system [-]
        hm2, sigma2 : float
            Median pressure head and std dev for matrix pores [cm, -]
        h0 : float
            Transition point [cm]
        taus : float, default 0.095
            Tortuosity parameter for bimodal [-]
        tautort : float, default 0.5
            Tortuosity exponent [-]
        hclip : float, default 6.0
            Maximum pore size constraint [cm]
        af : float, default 1.5
            Film flow exponent [-]
        optkc : str, default 'taus'
            Option for capillary conductivity calculation
        optknc : str, default 'pred'
            Option for non-capillary conductivity
        lvap : bool, default True
            Include vapor conductivity
        **kwargs : dict
            Additional parameters

        Returns:
        --------
        HydraulicResult : Contains ku and component breakdown
        """
        psi = np.atleast_1d(psi)
        w1 = 1.0 - w2

        # Get water content components
        theta_result = BimodalPDIKosugiFunctions.theta_from_psi(
            psi, temperature, thr, ths, hm1, sigma1, w2, hm2, sigma2, h0
        )

        # Saturation calculations
        g1 = BimodalPDIKosugiFunctions._se_kos(hm1, sigma1, psi)
        g2 = BimodalPDIKosugiFunctions._se_kos(hm2, sigma2, psi)
        gam = w1 * g1 + w2 * g2

        g10 = BimodalPDIKosugiFunctions._se_kos(hm1, sigma1, h0)
        g20 = BimodalPDIKosugiFunctions._se_kos(hm2, sigma2, h0)
        gam0 = w1 * g10 + w2 * g20

        sc = (gam - gam0) / (1.0 - gam0)
        sc = np.maximum(sc, 1e-16)  # Prevent division by zero

        ha = BimodalPDIKosugiFunctions._calculate_ha_bimodal(hm1, hm2, sigma1, sigma2, w1, w2, gam0)
        B = 0.2 * np.log(10)
        snc = _sncfun(psi, h0, ha, B)

        # Capillary conductivity with hclip
        F0 = BimodalPDIKosugiFunctions._F_kos_bimodal(w1, hm1, sigma1, w2, hm2, sigma2, g10, g20)

        if hclip > 0:
            gc1 = BimodalPDIKosugiFunctions._se_kos(hm1, sigma1, hclip)
            gc2 = BimodalPDIKosugiFunctions._se_kos(hm2, sigma2, hclip)
            gamclip = w1 * gc1 + w2 * gc2
            Fclip = BimodalPDIKosugiFunctions._F_kos_bimodal(w1, hm1, sigma1, w2, hm2, sigma2, gc1, gc2)

            # Split calculation at hclip
            mask_above = psi > hclip
            mask_below = psi <= hclip

            mua = np.zeros_like(psi)
            mua[mask_above] = BimodalPDIKosugiFunctions._F_kos_bimodal(
                w1, hm1, sigma1, w2, hm2, sigma2, g1[mask_above], g2[mask_above]
            ) - F0
            mua[mask_below] = (gam[mask_below] - gamclip) / hclip + Fclip - F0

            if optkc == 'taus':
                bet = _beta4kc(temperature)
                mua = mua / (1.0 - gam0)
                kc = bet * taus * sc**tautort * ((ths - thr) * mua)**2.0
            else:  # optkc == 'ksc'
                den = Fclip + (1.0 - gamclip) / hclip - F0
                mua = mua / den
                kc = taus * sc**tautort * mua**2.0
        else:
            # Without clip
            Fg = BimodalPDIKosugiFunctions._F_kos_bimodal(w1, hm1, sigma1, w2, hm2, sigma2, g1, g2)

            if optkc == 'taus':
                mua = (Fg - F0) / (1.0 - gam0)
                bet = _beta4kc(temperature)
                kc = bet * taus * sc**tautort * ((ths - thr) * mua)**2.0
            else:  # optkc == 'ksc'
                F1 = BimodalPDIKosugiFunctions._F_kos_bimodal(w1, hm1, sigma1, w2, hm2, sigma2, 1.0, 1.0)
                mua = (Fg - F0) / (F1 - F0)
                kc = taus * sc**tautort * mua**2.0

        # Non-capillary conductivity
        if optknc == 'pred':
            cf = _c4knc(temperature)
        else:
            cf = kwargs.get('cfilm', _c4knc(temperature))

        hm = 1.0e5  # Very high value for saturated condition
        gamm1 = BimodalPDIKosugiFunctions._se_kos(hm1, sigma1, hm)
        gamm2 = BimodalPDIKosugiFunctions._se_kos(hm2, sigma2, hm)
        gam_m = w1 * gamm1 + w2 * gamm2
        scm = (gam_m - gam0) / (1.0 - gam0)
        sncm = _sncfun(hm, h0, ha, B)
        wcm = (ths - thr) * scm + thr * sncm

        knc = cf * wcm * _krnc(af, h0, ha, snc)

        # Vapor conductivity
        if lvap:
            kv = _convap(theta_result.theta, ths, psi, temperature)
        else:
            kv = np.zeros_like(psi)

        ku = kc + knc + kv

        # Component breakdown
        components = {
            'ku': {
                'capillary': kc,
                'film': knc,
                'vapor': kv
            }
        }

        return HydraulicResult(ku=np.squeeze(ku), components=components)

    @staticmethod
    def psi_from_theta(theta, temperature, thr, ths, hm1, sigma1, w2, hm2, sigma2, h0, **kwargs):
        """Convert water content to matric potential (inverse problem).

        Uses root finding to invert theta(psi) relationship.

        Parameters:
        -----------
        theta : float or array_like
            Water content [-]
        temperature : float
            Temperature [°C]
        thr, ths : float
            Residual and saturated water content [-]
        hm1, sigma1 : float
            Parameters for macro pores
        w2 : float
            Weight of matrix pore system [-]
        hm2, sigma2 : float
            Parameters for matrix pores
        h0 : float
            Transition point [cm]
        **kwargs : dict
            Additional parameters

        Returns:
        --------
        HydraulicResult : Contains psi
        """
        from scipy.optimize import brentq

        theta = np.atleast_1d(theta)
        psi = np.zeros_like(theta)

        for i, th in enumerate(theta):
            def residual(log_psi):
                p = 10.0**log_psi
                result = BimodalPDIKosugiFunctions.theta_from_psi(
                    p, temperature, thr, ths, hm1, sigma1, w2, hm2, sigma2, h0, **kwargs
                )
                return result.theta - th

            try:
                # Search in log space from 0.1 to 1e7 cm
                log_psi = brentq(residual, -1, 7, xtol=1e-6)
                psi[i] = 10.0**log_psi
            except:
                # Fallback: use simple estimation
                psi[i] = 100.0

        return HydraulicResult(psi=np.squeeze(psi))

    @staticmethod
    def ku_from_theta(theta, temperature, thr, ths, hm1, sigma1, w2, hm2, sigma2, h0, **kwargs):
        """Convert water content to hydraulic conductivity.

        First converts theta -> psi, then psi -> ku.

        Parameters:
        -----------
        theta : float or array_like
            Water content [-]
        temperature : float
            Temperature [°C]
        (other parameters same as theta_from_psi)

        Returns:
        --------
        HydraulicResult : Contains ku and components
        """
        # First get psi
        psi_result = BimodalPDIKosugiFunctions.psi_from_theta(
            theta, temperature, thr, ths, hm1, sigma1, w2, hm2, sigma2, h0, **kwargs
        )

        # Then get ku from psi
        return BimodalPDIKosugiFunctions.ku_from_psi(
            psi_result.psi, temperature, thr, ths, hm1, sigma1, w2, hm2, sigma2, h0, **kwargs
        )

    @staticmethod
    def capacity(theta=None, psi=None, temperature=20.0, thr=None, ths=None,
                 hm1=None, sigma1=None, w2=None, hm2=None, sigma2=None, h0=None, **kwargs):
        """Calculate water capacity (dtheta/dpsi) for bimodal PDI Kosugi.

        Parameters:
        -----------
        theta : float or array_like, optional
            Water content [-]
        psi : float or array_like, optional
            Matric potential [cm]
        temperature : float
            Temperature [°C]
        (other parameters same as theta_from_psi)

        Returns:
        --------
        HydraulicResult : Contains capacity [1/cm]
        """
        if psi is None:
            # Convert theta to psi first
            psi_result = BimodalPDIKosugiFunctions.psi_from_theta(
                theta, temperature, thr, ths, hm1, sigma1, w2, hm2, sigma2, h0, **kwargs
            )
            psi = psi_result.psi

        psi = np.atleast_1d(psi)
        w1 = 1.0 - w2

        # Derivatives
        dgdh1 = BimodalPDIKosugiFunctions._dgdh_kos(hm1, sigma1, psi)
        dgdh2 = BimodalPDIKosugiFunctions._dgdh_kos(hm2, sigma2, psi)
        dgdh = w1 * dgdh1 + w2 * dgdh2

        # Non-capillary derivative
        g10 = BimodalPDIKosugiFunctions._se_kos(hm1, sigma1, h0)
        g20 = BimodalPDIKosugiFunctions._se_kos(hm2, sigma2, h0)
        gam0 = w1 * g10 + w2 * g20

        ha = BimodalPDIKosugiFunctions._calculate_ha_bimodal(hm1, hm2, sigma1, sigma2, w1, w2, gam0)
        B = 0.2 * np.log(10)
        dxdh = _dsncdh(psi, h0, ha, B)

        # Total capacity
        cap = (ths - thr) * dgdh / (1.0 - gam0) + thr * dxdh

        return HydraulicResult(capacity=np.squeeze(cap))


# Model registry
MODEL_FUNCTIONS = {
    'vg': VanGenuchtenFunctions(),
    'kosugi': KosugiFunctions(),
    'pdi_vg': PDIVanGenuchtenFunctions(),
    # Additional models would be added here
    'pdi_kosugi': KosugiFunctions(),  # Placeholder
    'pdi_fx': VanGenuchtenFunctions(),  # Placeholder
    'bimodal_vg': BimodalPDIVanGenuchtenFunctions(),
    'bimodal_kosugi': BimodalPDIKosugiFunctions()
}

def get_model_functions():
    """Get the registry of model functions."""
    return MODEL_FUNCTIONS

def list_available_models():
    """List all available model types."""
    return list(MODEL_FUNCTIONS.keys())