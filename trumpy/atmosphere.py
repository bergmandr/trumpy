from dataclasses import dataclass
from typing import Optional, Tuple
import numpy as np
import awkward as ak
from scipy.interpolate import CubicSpline, PchipInterpolator
from trumpy.cherenkov import CherenkovModel, NerlingCherenkov
from trumpy.fluorescence import FluorescenceModel

# Physical constants
UNIV_GAS_CONST = 8.31432      # J/(mol K)
AIR_MOLAR_MASS = 0.0289644    # kg/mol
G0 = 9.80665                  # m/s^2 (standard gravity)

# Cumulative ozone column depth (milli-atm-cm / Dobson units) at 0..39 km altitude,
# ported from legacy/src/airshower/scatter.c (originally from MCRU atten_rayl_ozon.f)
OZONE_COLUMN_DEPTH_DU = np.array([
    0.00, 3.20, 6.10, 8.60, 10.7, 12.7, 14.7, 16.6, 18.8, 21.2,
    24.2, 28.3, 33.9, 41.4, 50.4, 60.0, 69.9, 80.4, 92.0, 105.0,
    121.0, 138.0, 157.0, 176.0, 196.0, 214.0, 231.0, 246.0, 260.0, 271.0,
    281.0, 289.0, 296.0, 302.0, 307.0, 312.0, 315.0, 318.0, 321.0, 323.0,
], dtype=np.float64)
OZONE_TOP_DEPTH_DU = 325.0    # Cumulative ozone column depth (DU) for altitude >= 39 km
OZONE_TOP_DODH = 0.002        # Ozone gradient (atm-cm / km) for altitude >= 39 km

# Longtin desert aerosol Mie scattering phase function (sr^-1) at 2-deg steps from 0..180 deg,
# ported from legacy/src/airshower/scatter.c:262-277 (MCRU aerp.f)
MIE_PHASE_STEP = np.pi / 90.0
MIE_PHASE_TABLE = np.array([
    8.00e+02, 2.85e+00, 9.69e-01, 7.51e-01, 6.65e-01, 6.06e-01, 5.56e-01,
    5.11e-01, 4.69e-01, 4.30e-01, 3.94e-01, 3.60e-01, 3.29e-01, 3.00e-01,
    2.73e-01, 2.49e-01, 2.27e-01, 2.06e-01, 1.88e-01, 1.70e-01, 1.55e-01,
    1.43e-01, 1.32e-01, 1.20e-01, 1.08e-01, 9.65e-02, 8.95e-02, 8.24e-02,
    7.54e-02, 6.83e-02, 6.13e-02, 5.70e-02, 5.27e-02, 4.84e-02, 4.41e-02,
    3.98e-02, 3.72e-02, 3.46e-02, 3.21e-02, 2.95e-02, 2.69e-02, 2.53e-02,
    2.37e-02, 2.20e-02, 2.04e-02, 1.88e-02, 1.79e-02, 1.71e-02, 1.62e-02,
    1.54e-02, 1.45e-02, 1.40e-02, 1.36e-02, 1.31e-02, 1.27e-02, 1.22e-02,
    1.20e-02, 1.18e-02, 1.16e-02, 1.14e-02, 1.12e-02, 1.12e-02, 1.12e-02,
    1.12e-02, 1.12e-02, 1.12e-02, 1.13e-02, 1.15e-02, 1.16e-02, 1.18e-02,
    1.19e-02, 1.22e-02, 1.25e-02, 1.27e-02, 1.30e-02, 1.33e-02, 1.42e-02,
    1.52e-02, 1.61e-02, 1.71e-02, 1.80e-02, 2.01e-02, 2.21e-02, 2.42e-02,
    2.62e-02, 2.83e-02, 3.07e-02, 3.30e-02, 3.54e-02, 3.79e-02, 4.01e-02,
], dtype=np.float64)
_LOG_MIE_PHASE_TABLE = np.log(MIE_PHASE_TABLE)
RAYLEIGH_PHASE_NORM = 3.0 / (16.0 * np.pi)  # 5.96831037e-2 (scatter.c:313)

class AtmosphericProfile:
    """Continuous atmospheric profile via cubic splines."""
    
    def __init__(self, altitudes, densities, pressures, temperatures):
        # Sort by altitude just in case
        idx = np.argsort(altitudes)
        alt, rho, P, T = altitudes[idx], densities[idx], pressures[idx], temperatures[idx]
        
        # Fit continuous splines
        self._rho_spline = CubicSpline(alt, rho, extrapolate=True)
        self._P_spline = CubicSpline(alt, P, extrapolate=True)
        self._T_spline = CubicSpline(alt, T, extrapolate=True)
        
        # Grammage is the integral of density from altitude h to infinity.
        density_integral = self._rho_spline.antiderivative()
        
        # X(h) = integral from h to top_of_atmosphere
        top_of_atmos = 60000.0  # meters, from legacy constants.h
        total_depth = density_integral(top_of_atmos)
        
        # Evaluate cumulative grammage at our sample altitudes and fit a spline
        # 0.1 factor converts kg/m^2 to g/cm^2
        grammages = (total_depth - density_integral(alt)) * 0.1
        self._grammage_spline = CubicSpline(alt, grammages, extrapolate=True)
        self._top_of_atmos = top_of_atmos

        # Monotone inverse lookup: altitude(log(grammage)) for grammage > 0
        # Altitude is nearly linear in log(X), giving high accuracy up to ~59 km
        pos = grammages > 0.0
        g_pos = grammages[pos]
        a_pos = alt[pos]
        order = np.argsort(g_pos)
        g_asc = g_pos[order]
        a_asc = a_pos[order]
        strictly_inc = np.concatenate(([True], np.diff(g_asc) > 0.0))
        self._alt_from_log_grammage = PchipInterpolator(
            np.log(g_asc[strictly_inc]), a_asc[strictly_inc], extrapolate=True
        )
        self._min_pos_grammage = float(g_asc[strictly_inc][0])

    # Vectorized public accessors
    def get_density(self, altitude):
        return self._rho_spline(altitude)

    def get_pressure(self, altitude):
        return self._P_spline(altitude)

    def get_temperature(self, altitude):
        return self._T_spline(altitude)

    def get_grammage(self, altitude):
        """Returns vertical grammage (g/cm^2) at a given altitude."""
        return self._grammage_spline(altitude)

    def get_altitude_from_grammage(self, grammage):
        """Returns altitude (m) corresponding to vertical grammage (g/cm^2)."""
        g = np.asarray(grammage, dtype=np.float64)
        safe_g = np.where(g > 0.0, g, self._min_pos_grammage)
        alt = self._alt_from_log_grammage(np.log(safe_g))
        return np.where(g > 0.0, alt, self._top_of_atmos)
        
    def get_slant_depth(self, altitude, zenith_angle):
        """Flat earth approximation for tests."""
        return self.get_grammage(altitude) / np.cos(zenith_angle)

class GDASProfile(AtmosphericProfile):
    """Interpolates atmospheric profiles from awkward array GDAS records."""
    
    def __init__(self, gdas_records: ak.Array):
        # Record names align with legacy fdatmos_param_dst_common
        altitudes = ak.to_numpy(gdas_records["alt"])
        densities = ak.to_numpy(gdas_records["rho"])
        pressures = ak.to_numpy(gdas_records["pres"])
        temperatures = ak.to_numpy(gdas_records["temp"])
        
        # Inherit the spline generator for continuity
        super().__init__(altitudes, densities, pressures, temperatures)

class HydrostaticProfile(AtmosphericProfile):
    """Hydrostatic atmosphere model supporting layers with linear temperature gradients."""
    
    def __init__(self, layers=None):
        if layers is None:
            # Columns: [Base Altitude (m), Base Temp (K), Base Pressure (Pa), Lapse Rate (K/m)]
            self.layers = np.array([
                [0.0,     288.15, 101325.0,  -0.0065],
                [11000.0, 216.65, 22632.1,    0.0],
                [20000.0, 216.65, 5474.89,    0.001],
                [32000.0, 228.65, 868.019,    0.0028],
                [47000.0, 270.65, 110.906,    0.0],
                [51000.0, 270.65, 66.9389,   -0.0028],
                [71000.0, 214.65, 3.95642,   -0.002]
            ])
        else:
            self.layers = np.array(layers)
            
        # Sample over a fine grid to create the baseline arrays for the spline initialization
        altitudes = np.linspace(0, 100000.0, 1000)
        idx = np.searchsorted(self.layers[:, 0], altitudes, side='right') - 1
        idx = np.clip(idx, 0, len(self.layers) - 1)
        
        h_b = self.layers[idx, 0]
        T_b = self.layers[idx, 1]
        P_b = self.layers[idx, 2]
        L_b = self.layers[idx, 3]
        
        temperatures = T_b + L_b * (altitudes - h_b)
        
        pressures = np.empty_like(altitudes)
        isothermal = (L_b == 0)
        gradient = ~isothermal
        
        # Hydrostatic integration
        if np.any(gradient):
            exponent = (G0 * AIR_MOLAR_MASS) / (UNIV_GAS_CONST * L_b[gradient])
            pressures[gradient] = P_b[gradient] * (T_b[gradient] / temperatures[gradient]) ** exponent
            
        if np.any(isothermal):
            exponent = -(G0 * AIR_MOLAR_MASS * (altitudes[isothermal] - h_b[isothermal])) / (UNIV_GAS_CONST * T_b[isothermal])
            pressures[isothermal] = P_b[isothermal] * np.exp(exponent)
            
        densities = (pressures * AIR_MOLAR_MASS) / (UNIV_GAS_CONST * temperatures)
        
        super().__init__(altitudes, densities, pressures, temperatures)

@dataclass
class AerosolModel:
    hal: float              # Horizontal Attenuation Length (meters) at reference wavelength
    scale_height: float     # Aerosol scale height (meters)
    ref_wavelength: float   # Reference wavelength (e.g., 355e-9 meters)
    gamma: float = 1.0      # Wavelength dependence exponent (typically ~1.0 for Mie)

    def mie_optical_depth(self, alt_a, alt_b, distances, wavelengths):
        """
        Calculates Mie optical depth for (N, M) paths and (W,) wavelengths.
        alt_a: shape (N, 1)
        alt_b: shape (1, M)
        distances: shape (N, M)
        wavelengths: shape (W,)
        """
        dh = alt_b - alt_a
        
        # Analytic integral of exp(-h / scale_height)
        # Handle perfectly horizontal rays (dh == 0) with np.where
        safe_dh = np.where(np.abs(dh) > 1e-3, dh, 1.0)
        effective_path = np.where(
            np.abs(dh) > 1e-3,
            distances * (self.scale_height / safe_dh) * (
                np.exp(-alt_a / self.scale_height) - np.exp(-alt_b / self.scale_height)
            ),
            distances * np.exp(-alt_a / self.scale_height) # Horizontal limit
        )
        
        # tau_base shape: (N, M)
        tau_base = effective_path / self.hal
        
        # Apply wavelength scaling (lambda_ref / lambda)^gamma
        # Broadcast (N, M, 1) * (W,) -> (N, M, W)
        wl_scaling = (self.ref_wavelength / wavelengths) ** self.gamma
        
        return tau_base[..., np.newaxis] * wl_scaling

class Atmosphere:
    """Manages the atmospheric state and computes optical transmission, fluorescence, and Cherenkov light."""

    def __init__(
        self,
        profile: AtmosphericProfile,
        aerosol: AerosolModel,
        fy_model: FluorescenceModel,
        rayleigh_ref_grammage: float = 2969.6,
        rayleigh_ref_wl: float = 400.0,
        cv_model: Optional[CherenkovModel] = None,
    ):
        self.profile = profile
        self.aerosol = aerosol
        self.fy_model = fy_model
        self.rayleigh_ref_grammage = rayleigh_ref_grammage
        self.rayleigh_ref_wl = rayleigh_ref_wl
        self.cv_model = NerlingCherenkov() if cv_model is None else cv_model

    # Expose profile getters to satisfy AtmosphereModel protocol
    def get_density(self, altitudes): return self.profile.get_density(altitudes)
    def get_pressure(self, altitudes): return self.profile.get_pressure(altitudes)
    def get_temperature(self, altitudes): return self.profile.get_temperature(altitudes)
    def get_grammage(self, altitudes): return self.profile.get_grammage(altitudes)
    def get_altitude_from_grammage(self, grammage): return self.profile.get_altitude_from_grammage(grammage)
    def get_slant_depth(self, altitudes, zenith_angle): return self.profile.get_slant_depth(altitudes, zenith_angle)

    @staticmethod
    def mie_scatter_function(q: np.ndarray) -> np.ndarray:
        """
        Vectorized Longtin desert aerosol Mie scattering phase function (sr^-1),
        ported from mieScatterFunction in legacy/src/airshower/scatter.c:279-290.
        """
        q_arr = np.clip(np.asarray(q, dtype=np.float64), 0.0, np.pi)
        k = np.clip(
            np.floor(q_arr / MIE_PHASE_STEP).astype(np.intp),
            0,
            len(MIE_PHASE_TABLE) - 2,
        )
        frac = (q_arr - k * MIE_PHASE_STEP) / MIE_PHASE_STEP
        log_p0 = _LOG_MIE_PHASE_TABLE[k]
        log_p1 = _LOG_MIE_PHASE_TABLE[k + 1]
        return np.exp(log_p0 + frac * (log_p1 - log_p0))

    @staticmethod
    def rayleigh_scatter_function(q: np.ndarray) -> np.ndarray:
        """
        Vectorized Rayleigh scattering phase function (sr^-1),
        ported from rayleighScatterFunction in legacy/src/airshower/scatter.c:314-318.
        """
        cq = np.cos(np.asarray(q, dtype=np.float64))
        return (1.0 + cq * cq) * RAYLEIGH_PHASE_NORM

    def rayleigh_optical_depth(
        self, slant_grammage: np.ndarray, wavelengths: np.ndarray
    ) -> np.ndarray:
        """Calculates Rayleigh optical depth for slant grammage (g/cm^2) and wavelengths (nm)."""
        dx = np.asarray(slant_grammage, dtype=np.float64)
        wl = np.atleast_1d(np.asarray(wavelengths, dtype=np.float64))
        tau_ray_base = dx / self.rayleigh_ref_grammage
        wl_scaling_ray = (self.rayleigh_ref_wl / wl) ** 4
        return tau_ray_base[..., np.newaxis] * wl_scaling_ray

    def get_rayleigh_scatter_fraction(
        self, dx: np.ndarray, wavelengths: np.ndarray
    ) -> np.ndarray:
        """
        Vectorized port of getRayleighScatterFraction in legacy/src/airshower/scatter.c.
        Returns fraction of light scattered by air molecules across slant depth dx (g/cm^2).
        """
        return 1.0 - np.exp(-self.rayleigh_optical_depth(dx, wavelengths))

    def get_mie_scatter_fraction(
        self,
        alt_a: np.ndarray,
        alt_b: np.ndarray,
        distances: np.ndarray,
        wavelengths: np.ndarray,
    ) -> np.ndarray:
        """
        Vectorized port of getMieScatterFraction in legacy/src/airshower/scatter.c.
        Returns fraction of light scattered by aerosols along path (alt_a -> alt_b, distances).
        """
        return 1.0 - np.exp(
            -self.aerosol.mie_optical_depth(alt_a, alt_b, distances, wavelengths)
        )

    @staticmethod
    def _ozone_column_and_gradient(h_km: np.ndarray):
        """
        Interpolates cumulative ozone column depth (DU) and vertical gradient
        d(ozone)/dh (atm-cm/km) at altitude h_km (km), matching scatter.c.
        """
        h_clamped = np.maximum(h_km, 0.0)
        below_top = h_clamped < 39.0
        k = np.clip(np.floor(h_clamped).astype(np.intp), 0, 38)
        delta = h_clamped - k

        oz_interp = (
            (1.0 - delta) * OZONE_COLUMN_DEPTH_DU[k]
            + delta * OZONE_COLUMN_DEPTH_DU[k + 1]
        )
        dodh_interp = (
            OZONE_COLUMN_DEPTH_DU[k + 1] - OZONE_COLUMN_DEPTH_DU[k]
        ) * 1.0e-3

        oz = np.where(below_top, oz_interp, OZONE_TOP_DEPTH_DU)
        dodh = np.where(below_top, dodh_interp, OZONE_TOP_DODH)
        return oz, dodh

    @classmethod
    def ozone_optical_depth(
        cls,
        alt_a: np.ndarray,
        alt_b: np.ndarray,
        distances: np.ndarray,
        wavelengths: np.ndarray,
    ) -> np.ndarray:
        """
        Calculates ozone optical depth for (N, M) paths and (W,) wavelengths,
        vectorized from getOzoneAbsorbtionFraction in legacy/src/airshower/scatter.c.

        alt_a: shape (N, 1) altitudes in meters
        alt_b: shape (1, M) altitudes in meters
        distances: shape (N, M) path lengths in meters
        wavelengths: shape (W,) wavelength band centers in nm

        Returns:
            tau_ozone: shape (N, M, W)
        """
        alt_a = np.asarray(alt_a, dtype=np.float64)
        alt_b = np.asarray(alt_b, dtype=np.float64)
        dl_km = np.asarray(distances, dtype=np.float64) * 1.0e-3
        wl = np.atleast_1d(np.asarray(wavelengths, dtype=np.float64))

        h1 = np.maximum(alt_a, alt_b) * 1.0e-3
        h2 = np.minimum(alt_a, alt_b) * 1.0e-3
        dh = h1 - h2

        oz1, dodh1 = cls._ozone_column_and_gradient(h1)
        oz2, dodh2 = cls._ozone_column_and_gradient(h2)

        ozfac = (oz1 - oz2) * 1.0e-3
        dodh = 0.5 * (dodh1 + dodh2)

        # For near-horizontal paths (dh < 0.1 km), use local average gradient * dl;
        # otherwise use column difference / cos(zenith) = ozfac * dl / dh.
        safe_dh = np.where(dh >= 0.1, dh, 1.0)
        ozone_path = np.where(
            dh < 0.1,
            dodh * dl_km,
            ozfac * (dl_km / safe_dh),
        )

        # Ozone absorption coefficient ozab(lambda) from scatter.c:54 (wl in nm)
        ozab = np.exp(5.25 - 11.0 * (wl - 280.0) / 80.0)

        return ozone_path[..., np.newaxis] * ozab

    @classmethod
    def get_ozone_absorption_fraction(
        cls,
        alt_a: np.ndarray,
        alt_b: np.ndarray,
        distances: np.ndarray,
        wavelengths: np.ndarray,
    ) -> np.ndarray:
        """
        Vectorized port of getOzoneAbsorbtionFraction from legacy scatter.c
        (referenced in fdsite.c). Returns fraction of light absorbed by ozone (0..1).
        """
        return 1.0 - np.exp(-cls.ozone_optical_depth(alt_a, alt_b, distances, wavelengths))

    def _path_transmission(
        self,
        alt_a: np.ndarray,
        alt_b: np.ndarray,
        distances: np.ndarray,
        wavelengths: np.ndarray,
    ) -> np.ndarray:
        """Computes Rayleigh * Mie * Ozone transmission for arbitrary broadcastable path arrays."""
        dh = alt_a - alt_b
        grammage_a = self.profile.get_grammage(alt_a)
        grammage_b = self.profile.get_grammage(alt_b)

        # Average density = dX / dh; multiply by distance for total slant grammage (g/cm^2)
        safe_abs_dh = np.where(np.abs(dh) > 1e-3, np.abs(dh), 1.0)
        slant_grammage = np.where(
            np.abs(dh) > 1e-3,
            np.abs(grammage_a - grammage_b) / safe_abs_dh * distances,
            self.profile.get_density(alt_a) * distances * 0.1,
        )

        tau_ray = self.rayleigh_optical_depth(slant_grammage, wavelengths)
        tau_mie = self.aerosol.mie_optical_depth(alt_a, alt_b, distances, wavelengths)
        tau_ozone = self.ozone_optical_depth(alt_a, alt_b, distances, wavelengths)
        return np.exp(-(tau_ray + tau_mie + tau_ozone))

    def get_transmission(self, emission_points, mirror_centers, wavelengths):
        """
        emission_points: (N, 3) 
        mirror_centers: (M, 3)
        wavelengths: (W,)
        
        Returns:
            transmission: (N, M, W)
        """
        alt_a = emission_points[:, 2][:, np.newaxis]
        alt_b = mirror_centers[:, 2][np.newaxis, :]
        
        diff_vectors = emission_points[:, np.newaxis, :] - mirror_centers[np.newaxis, :, :]
        distances = np.linalg.norm(diff_vectors, axis=2)

        return self._path_transmission(alt_a, alt_b, distances, wavelengths)

    def get_fluorescence_yield(self, altitudes: np.ndarray, dedep: np.ndarray, wavelengths: np.ndarray) -> np.ndarray:
        """
        Calculates the total fluorescence photons produced across all segments.
        
        altitudes: (N,) array of segment altitudes
        dedep: (N,) array of energy deposited in MeV for each segment
        wavelengths: (W,) array of wavelength band centers
        
        Returns: (N, W) array of total photons emitted per segment per wavelength
        """
        rho = self.profile.get_density(altitudes)
        temp = self.profile.get_temperature(altitudes)        
        specific_yield = self.fy_model.yield_per_mev(rho, temp, wavelengths)
        total_photons = specific_yield * dedep[:, np.newaxis]
        
        return total_photons

    def get_cherenkov_production(
        self,
        positions: np.ndarray,
        track_uv: np.ndarray,
        dlseg: np.ndarray,
        dlmid: np.ndarray,
        dxseg: np.ndarray,
        age: np.ndarray,
        nch: np.ndarray,
        wavelengths: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """
        Computes Cherenkov photon production (pcv) and accumulated beam (ncv)
        along a shower track, ported from fillTrackLight in legacy/src/airshower/track.c.

        Convention matches track.h / track.c:
          - pcv[0] = 0, pcv[i] = photons added to beam during segment i - 1
          - ncv[0] = 0, ncv[i] = attenuated beam at top of segment i
            (ncv[i] = att_seg[i-1] * ncv[i-1] + pcv[i])

        Returns:
            (pcv, ncv), each of shape (N, W)
        """
        positions = np.asarray(positions, dtype=np.float64)
        track_uv = np.asarray(track_uv, dtype=np.float64)
        dlmid = np.asarray(dlmid, dtype=np.float64)
        dxseg = np.asarray(dxseg, dtype=np.float64)
        age = np.asarray(age, dtype=np.float64)
        nch = np.asarray(nch, dtype=np.float64)
        wl = np.atleast_1d(np.asarray(wavelengths, dtype=np.float64))

        nseg = positions.shape[0]
        nwl = wl.shape[0]
        pcv = np.zeros((nseg, nwl), dtype=np.float64)
        ncv = np.zeros((nseg, nwl), dtype=np.float64)

        if nseg < 2 or nwl == 0:
            return pcv, ncv

        # Segment-to-segment optical transmission along segments 0..N-2 (track.c:259-260)
        alt_top = positions[:-1, 2]
        alt_next = positions[1:, 2]
        seg_dist = np.linalg.norm(positions[1:] - positions[:-1], axis=1)
        att_seg = self._path_transmission(alt_top, alt_next, seg_dist, wl)  # (N-1, W)

        # Cherenkov production rate at midpoint of previous segment (track.c:266, 309)
        alt_mid_prev = alt_top + dlmid[:-1] * track_uv[2]
        rho_prev = self.profile.get_density(alt_mid_prev)
        press_prev = self.profile.get_pressure(alt_mid_prev)
        temp_prev = self.profile.get_temperature(alt_mid_prev)

        dncv = self.cv_model.photon_increment_rate(
            age[:-1], rho_prev, press_prev, temp_prev, wl
        )  # (N-1, W)

        pcv[1:] = (dxseg[:-1] * nch[:-1])[:, np.newaxis] * dncv

        # Underflow-safe linear recurrence for the attenuated Cherenkov beam (track.c:310)
        for i in range(1, nseg):
            ncv[i] = att_seg[i - 1] * ncv[i - 1] + pcv[i]

        return pcv, ncv

    def get_cherenkov_scatter_fractions(
        self,
        positions: np.ndarray,
        track_uv: np.ndarray,
        dlseg: np.ndarray,
        dxseg: np.ndarray,
        wavelengths: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """
        Computes per-segment Mie and Rayleigh scattering fractions (fmie, fray)
        along each track segment, ported from getObservedTrackGeom in fdsite.c:139-145.

        Returns:
            (fmie, fray), each of shape (N, W)
        """
        positions = np.asarray(positions, dtype=np.float64)
        track_uv = np.asarray(track_uv, dtype=np.float64)
        dlseg = np.asarray(dlseg, dtype=np.float64)
        dxseg = np.asarray(dxseg, dtype=np.float64)
        wl = np.atleast_1d(np.asarray(wavelengths, dtype=np.float64))

        alt_a = positions[:, 2]
        alt_b = alt_a + dlseg * track_uv[2]
        fmie = self.get_mie_scatter_fraction(alt_a, alt_b, dlseg, wl)
        fray = self.get_rayleigh_scatter_fraction(dxseg, wl)
        return fmie, fray

    def get_cherenkov_phase_functions(
        self,
        altitudes: np.ndarray,
        ages: np.ndarray,
        q_view: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Evaluates direct Cherenkov, Mie, and Rayleigh scattering phase functions (sr^-1)
        at segment midpoints and viewing angles q_view, matching fdsite.c:283-285.

        Returns:
            (pf_cer, pf_mie, pf_ray), each of shape (N,)
        """
        alts = np.atleast_1d(np.asarray(altitudes, dtype=np.float64))
        press = self.profile.get_pressure(alts)
        temp = self.profile.get_temperature(alts)
        pf_cer = self.cv_model.phase_function(ages, press, temp, q_view)
        pf_mie = self.mie_scatter_function(q_view)
        pf_ray = self.rayleigh_scatter_function(q_view)
        return pf_cer, pf_mie, pf_ray

    