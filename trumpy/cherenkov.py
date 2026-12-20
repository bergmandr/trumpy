from typing import Optional, Protocol, Tuple
import numpy as np


# Physical constants (from legacy/inc/constants.h and atmosphere-withdb.c)
ELECTRON_MASS_EV = 5.10991918e5     # eV / c^2
TWO_PI_ALPHA = 4.5850618e-2         # 2 * pi * fine-structure constant
# NIST air refractivity coefficient: 7.86e-4 K/kPa = 7.86e-7 K/Pa
DELTA_COEFFICIENT_PA = 7.86e-7      # K / Pa

# Nerling et al., Astropart. Phys. 24 (2006) 421-437 (legacy/src/airshower/nerling.c)
# Differential electron energy spectrum parameters for DEDX_MODEL == 1 (E_cut = 1 MeV)
NERLING_A0K0 = 1.45098e-1
NERLING_A0K1 = 6.20114
NERLING_A0K2 = -5.96851e-1
NERLING_A1A = 6.42522
NERLING_A1B = 1.53183
NERLING_A2A = 1.68168e2
NERLING_A2B = 4.21368e1

# Cherenkov angular phase function parameters (Nerling Eq. 21, nerling.c:53-64)
NERLING_A0 = 4.2489e-1
NERLING_A1 = 5.8371e-1
NERLING_A2 = -8.2373e-2
NERLING_B0 = 5.5108e-2
NERLING_B1 = -9.5587e-2
NERLING_B2 = 5.6952e-2
NERLING_ALPHA = 0.62694
NERLING_BETA = 0.60590
NERLING_ALPHA_PRIME = 10.509
NERLING_BETA_PRIME = -4.9644


class CherenkovModel(Protocol):
    def photon_increment_rate(
        self,
        age: np.ndarray,
        density: np.ndarray,
        pressure: np.ndarray,
        temperature: np.ndarray,
        wavelengths: np.ndarray,
    ) -> np.ndarray:
        """
        Returns the number of Cherenkov photons produced per charged particle
        per g/cm^2 of slant depth: (1 / N_ch) * dN_gamma / dX.

        age: (N,) shower age array
        density: (N,) local air density in kg/m^3
        pressure: (N,) local air pressure in Pa
        temperature: (N,) local air temperature in K
        wavelengths: (W,) wavelength band centers in nm
        Returns: (N, W) array in photons / particle / (g/cm^2)
        """
        ...

    def phase_function(
        self,
        age: np.ndarray,
        pressure: np.ndarray,
        temperature: np.ndarray,
        view_angle: np.ndarray,
    ) -> np.ndarray:
        """
        Returns the Cherenkov angular phase function dN / (N dOmega) in sr^-1,
        normalized such that integral_0^pi pf(q) * 2*pi*sin(q) dq = 1.

        age: (N,) shower age array
        pressure: (N,) local air pressure in Pa
        temperature: (N,) local air temperature in K
        view_angle: (N,) viewing angle from shower axis in radians
        Returns: (N,) array in sr^-1
        """
        ...


class NerlingCherenkov:
    """
    Vectorized Nerling et al. (2006) Cherenkov light production and angular
    distribution model, ported from legacy/src/airshower/nerling.c.
    """

    def __init__(
        self,
        traditional_phase: bool = True,
        bin_width: Optional[float] = None,
        broadband_range_nm: Tuple[float, float] = (300.0, 400.0),
        n_quad_nodes: int = 48,
    ):
        """
        Parameters
        ----------
        traditional_phase : bool
            If True (default, matching #define CVPHASE_TRADITIONAL in nerling.c),
            uses the single-exponential approximation (Nerling Eq. 11).
            If False, uses the full age-dependent two-exponential fit (Nerling Eq. 21).
        bin_width : float, optional
            Optional explicit wavelength bin width in nm for cv_spectrum.
        broadband_range_nm : (float, float)
            Default (lambda_lo, lambda_hi) in nm used when wavelengths has length 1
            and bin_width is None.
        n_quad_nodes : int
            Number of Gauss-Legendre quadrature nodes over the 4-decade energy
            integration window [log10(E_th), log10(E_th) + 4].
        """
        self.traditional_phase = bool(traditional_phase)
        self.bin_width = bin_width
        self.broadband_range_nm = (float(broadband_range_nm[0]), float(broadband_range_nm[1]))
        if self.broadband_range_nm[0] <= 0.0 or self.broadband_range_nm[1] <= self.broadband_range_nm[0]:
            raise ValueError(f"Invalid broadband_range_nm: {self.broadband_range_nm}")

        # Precompute Gauss-Legendre nodes/weights mapped from [-1, 1] to u in [0, 4]
        x_nodes, w_nodes = np.polynomial.legendre.leggauss(n_quad_nodes)
        self._quad_u = 2.0 * (x_nodes + 1.0)            # shape (Q,)
        self._quad_du = 2.0 * w_nodes                   # shape (Q,)
        self._quad_scale_e = np.power(10.0, self._quad_u)
        # 1 - 10^(-2u) = -expm1(-2 * ln(10) * u), cancellation-free near u = 0
        self._quad_one_minus_inv_sq = -np.expm1(-2.0 * np.log(10.0) * self._quad_u)

    @staticmethod
    def get_delta(pressure: np.ndarray, temperature: np.ndarray) -> np.ndarray:
        """
        Air refractive index excess delta = n - 1, ported from getDeltaByPressTemp
        in legacy/src/airshower/atmosphere-withdb.c.

        pressure : Pa, temperature : K
        """
        p = np.asarray(pressure, dtype=np.float64)
        t = np.asarray(temperature, dtype=np.float64)
        safe_t = np.where(t > 0.0, t, 1.0)
        return np.where((p > 0.0) & (t > 0.0), DELTA_COEFFICIENT_PA * p / safe_t, 0.0)

    @staticmethod
    def threshold_energy_ev(delta: np.ndarray) -> np.ndarray:
        """Cherenkov threshold electron energy E_th = m_e / sqrt(2 * delta) in eV."""
        d = np.asarray(delta, dtype=np.float64)
        safe_d = np.where(d > 0.0, d, 1.0)
        return np.where(d > 0.0, ELECTRON_MASS_EV / np.sqrt(2.0 * safe_d), np.inf)

    @staticmethod
    def differential_electron_spectrum(
        age: np.ndarray, energy_ev: np.ndarray
    ) -> np.ndarray:
        """
        Normalized differential electron energy spectrum f_e(s, E) = (1/N_e) dN_e / d(ln E),
        ported from getDifferentialElectronSpectrum in nerling.c:195-210.
        """
        s = np.asarray(age, dtype=np.float64)
        e_mev = np.asarray(energy_ev, dtype=np.float64) * 1.0e-6

        a = e_mev * NERLING_A0K0 * np.exp(NERLING_A0K1 * s + NERLING_A0K2 * s * s)
        b = e_mev + NERLING_A1A - NERLING_A1B * s
        c = e_mev + NERLING_A2A - NERLING_A2B * s
        return a * np.power(c, -s) / b

    def cherenkov_integral(self, age: np.ndarray, delta: np.ndarray) -> np.ndarray:
        """
        Vectorized evaluation of the Nerling Cherenkov electron-spectrum integral:
            I(s, delta) = ln(10) * integral_{lE0}^{lE0+4} (2*delta - m_e^2/E^2) f_e(s, E) d(log10 E)
        matching nerling.c:336-343.
        """
        s = np.atleast_1d(np.asarray(age, dtype=np.float64))
        d = np.atleast_1d(np.asarray(delta, dtype=np.float64))
        if s.shape != d.shape:
            raise ValueError(f"age and delta must have the same shape, got {s.shape} and {d.shape}")

        result = np.zeros_like(s, dtype=np.float64)
        valid = (s > 0.0) & (s <= 3.0) & (d > 0.0)
        if not np.any(valid):
            return result

        s_v = s[valid][:, np.newaxis]                           # (M, 1)
        d_v = d[valid][:, np.newaxis]                           # (M, 1)
        e_th = ELECTRON_MASS_EV / np.sqrt(2.0 * d_v)            # (M, 1)

        # Broadcast to (M, Q) across quadrature nodes
        e_grid = e_th * self._quad_scale_e[np.newaxis, :]       # (M, Q) in eV
        f_e = self.differential_electron_spectrum(s_v, e_grid)  # (M, Q)
        # y = 2 * delta - m_e^2 / E^2 = 2 * delta * (1 - 10^(-2u))
        y = 2.0 * d_v * self._quad_one_minus_inv_sq[np.newaxis, :]

        integrand = y * f_e
        result[valid] = np.log(10.0) * (integrand @ self._quad_du)
        return result

    def cv_spectrum(
        self, wavelengths: np.ndarray, bin_width: Optional[float] = None
    ) -> np.ndarray:
        """
        Frank-Tamm spectral integral int_{wl_lo}^{wl_hi} (2*pi*alpha / lambda^2) dlambda
        in units of cm^-1, matching cvspectrum in nerling.c:257-263.

        Parameters
        ----------
        wavelengths : (W,) array-like
            Strictly increasing wavelength band centers in nm.
        bin_width : float, optional
            Explicit bin width in nm. If None and W >= 2, contiguous edges are
            inferred from adjacent midpoints. If None and W == 1, integrates over
            self.broadband_range_nm.

        Returns
        -------
        np.ndarray
            (W,) array in cm^-1.
        """
        wl = np.atleast_1d(np.asarray(wavelengths, dtype=np.float64))
        if wl.ndim != 1:
            raise ValueError(f"wavelengths must be 1D, got shape {wl.shape}")

        n_bands = wl.shape[0]
        if n_bands == 0:
            return np.zeros(0, dtype=np.float64)

        width = self.bin_width if bin_width is None else bin_width

        if n_bands == 1 and width is None:
            lo_nm = np.array([self.broadband_range_nm[0]], dtype=np.float64)
            hi_nm = np.array([self.broadband_range_nm[1]], dtype=np.float64)
        else:
            if n_bands >= 2 and np.any(np.diff(wl) <= 0.0):
                raise ValueError("wavelengths must be strictly increasing")

            if width is not None:
                if width <= 0.0:
                    raise ValueError(f"bin_width must be positive, got {width}")
                lo_nm = wl - 0.5 * width
                hi_nm = wl + 0.5 * width
            else:
                edges = np.empty(n_bands + 1, dtype=np.float64)
                edges[0] = wl[0] - 0.5 * (wl[1] - wl[0])
                edges[1:-1] = 0.5 * (wl[:-1] + wl[1:])
                edges[-1] = wl[-1] + 0.5 * (wl[-1] - wl[-2])
                lo_nm = edges[:-1]
                hi_nm = edges[1:]

        if np.any(lo_nm <= 0.0) or np.any(hi_nm <= lo_nm):
            raise ValueError("Inferred wavelength bin edges must be strictly positive")

        lo_m = lo_nm * 1.0e-9
        hi_m = hi_nm * 1.0e-9
        # Integral of 2*pi*alpha / lambda^2 from lo_m to hi_m, converted m^-1 -> cm^-1 (/ 100)
        return (TWO_PI_ALPHA / lo_m - TWO_PI_ALPHA / hi_m) / 100.0

    def photon_increment_rate(
        self,
        age: np.ndarray,
        density: np.ndarray,
        pressure: np.ndarray,
        temperature: np.ndarray,
        wavelengths: np.ndarray,
    ) -> np.ndarray:
        """
        Vectorized port of getCvPhotonIncrRate in legacy/src/airshower/nerling.c.

        Parameters
        ----------
        age : (N,) array-like
            Shower age at segment midpoints.
        density : (N,) array-like
            Local air density in kg/m^3.
        pressure : (N,) array-like
            Local air pressure in Pa.
        temperature : (N,) array-like
            Local air temperature in K.
        wavelengths : (W,) array-like
            Wavelength band centers in nm.

        Returns
        -------
        np.ndarray
            (N, W) Cherenkov photons produced per charged particle per g/cm^2.
        """
        s = np.atleast_1d(np.asarray(age, dtype=np.float64))
        rho_kg_m3 = np.atleast_1d(np.asarray(density, dtype=np.float64))
        p = np.atleast_1d(np.asarray(pressure, dtype=np.float64))
        t = np.atleast_1d(np.asarray(temperature, dtype=np.float64))

        if not (s.shape == rho_kg_m3.shape == p.shape == t.shape):
            raise ValueError(
                f"age, density, pressure, and temperature must share the same shape, got "
                f"{s.shape}, {rho_kg_m3.shape}, {p.shape}, {t.shape}"
            )

        delta = self.get_delta(p, t)
        cki = self.cherenkov_integral(s, delta)                 # (N,)
        cv_spec = self.cv_spectrum(wavelengths)                 # (W,) in cm^-1

        # Convert density kg/m^3 -> g/cm^3 (matching nerling.c:346)
        rho_g_cm3 = rho_kg_m3 * 1.0e-3
        safe_rho = np.where(rho_g_cm3 > 0.0, rho_g_cm3, 1.0)
        rate_scale = np.where(rho_g_cm3 > 0.0, cki / safe_rho, 0.0)

        return rate_scale[:, np.newaxis] * cv_spec[np.newaxis, :]

    def phase_function(
        self,
        age: np.ndarray,
        pressure: np.ndarray,
        temperature: np.ndarray,
        view_angle: np.ndarray,
    ) -> np.ndarray:
        """
        Vectorized port of cvPhaseFunction in legacy/src/airshower/nerling.c:369-416.

        Parameters
        ----------
        age : (N,) array-like
            Shower age.
        pressure : (N,) array-like
            Local air pressure in Pa.
        temperature : (N,) array-like
            Local air temperature in K.
        view_angle : (N,) array-like
            Angle from shower axis in radians.

        Returns
        -------
        np.ndarray
            (N,) phase function values in sr^-1.
        """
        s = np.atleast_1d(np.asarray(age, dtype=np.float64))
        p = np.atleast_1d(np.asarray(pressure, dtype=np.float64))
        t = np.atleast_1d(np.asarray(temperature, dtype=np.float64))
        q = np.atleast_1d(np.asarray(view_angle, dtype=np.float64))

        delta = self.get_delta(p, t)
        valid = delta > 0.0
        safe_delta = np.where(valid, delta, 1.0)
        eth_mev = (ELECTRON_MASS_EV * 1.0e-6) / np.sqrt(2.0 * safe_delta)

        if self.traditional_phase:
            # Nerling Eq. 11 (CVPHASE_TRADITIONAL in nerling.c:385-386)
            qc = 0.83 * np.power(eth_mev, -0.67)
            pf = np.exp(-q / qc) / qc
        else:
            # Nerling Eq. 21 (nerling.c:390-409)
            a = NERLING_A0 + NERLING_A1 * s + NERLING_A2 * s * s
            b = NERLING_B0 + NERLING_B1 * s + NERLING_B2 * s * s
            qc = NERLING_ALPHA * np.power(eth_mev, -NERLING_BETA)
            qcc = (NERLING_ALPHA_PRIME + NERLING_BETA_PRIME * s) * qc

            safe_qc = np.where(qc > 0.0, qc, 1.0)
            safe_qcc = np.where(qcc > 0.0, qcc, 1.0)
            pf_a = np.where(qc > 0.0, a * np.exp(-q / safe_qc) / safe_qc, 0.0)
            pf_b = np.where(qcc > 0.0, b * np.exp(-q / safe_qcc) / safe_qcc, 0.0)
            pf = pf_a + pf_b

        sin_q = np.maximum(np.sin(q), 1.0e-12)
        return np.where(valid, pf / (2.0 * np.pi * sin_q), 0.0)
