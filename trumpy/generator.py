from dataclasses import dataclass
from typing import Any, Callable, Dict, Optional, Protocol, Sequence, Tuple, Union
import numpy as np

from trumpy.atmosphere import Atmosphere
from trumpy.shower import (
    GaisserHillasProfile,
    get_moliere_radius,
    nerling_alpha_eff,
    shower_age,
)
from trumpy.telescope import SPEED_OF_LIGHT
from trumpy.track import Track


# =====================================================================
# Ground Impact Regions (Circle & Arbitrary Simple Polygon)
# =====================================================================

class ImpactRegion(Protocol):
    @property
    def area_m2(self) -> float:
        """Surface area of the impact region in m^2."""
        ...

    def contains(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """Returns boolean mask indicating which (x, y) points lie inside the region."""
        ...

    def sample(
        self, rng: np.random.Generator, size: Optional[int] = None
    ) -> np.ndarray:
        """Samples uniform random (x, y) impact coordinates in meters."""
        ...


@dataclass
class CircleImpactRegion:
    """Circular ground impact region centered at `center_xy` with radius `radius_m`."""
    center_xy: Tuple[float, float] = (0.0, 0.0)
    radius_m: float = 20000.0

    def __post_init__(self):
        self.center_xy = (float(self.center_xy[0]), float(self.center_xy[1]))
        self.radius_m = float(self.radius_m)
        if self.radius_m <= 0.0:
            raise ValueError(f"radius_m must be positive, got {self.radius_m}")

    @property
    def area_m2(self) -> float:
        return float(np.pi * self.radius_m ** 2)

    def contains(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        dx = np.asarray(x, dtype=np.float64) - self.center_xy[0]
        dy = np.asarray(y, dtype=np.float64) - self.center_xy[1]
        return (dx * dx + dy * dy) <= (self.radius_m ** 2)

    def sample(
        self, rng: np.random.Generator, size: Optional[int] = None
    ) -> np.ndarray:
        n = 1 if size is None else int(size)
        r = self.radius_m * np.sqrt(rng.random(n))
        phi = 2.0 * np.pi * rng.random(n)
        xy = np.column_stack(
            [self.center_xy[0] + r * np.cos(phi), self.center_xy[1] + r * np.sin(phi)]
        )
        return xy[0] if size is None else xy


class PolygonImpactRegion:
    """
    Arbitrary simple 2D polygon ground impact region (convex or non-convex)
    defined by ordered vertex coordinates `vertices_xy` of shape (V, 2) in meters.
    """

    def __init__(self, vertices_xy: Sequence[Sequence[float]]):
        verts = np.asarray(vertices_xy, dtype=np.float64)
        if verts.ndim != 2 or verts.shape[1] != 2 or verts.shape[0] < 3:
            raise ValueError(
                f"vertices_xy must have shape (V, 2) with V >= 3, got {verts.shape}"
            )
        self.vertices = verts.copy()
        self._x_min = float(np.min(verts[:, 0]))
        self._x_max = float(np.max(verts[:, 0]))
        self._y_min = float(np.min(verts[:, 1]))
        self._y_max = float(np.max(verts[:, 1]))

        # Exact polygon area via the Shoelace formula
        x = verts[:, 0]
        y = verts[:, 1]
        x_next = np.roll(x, -1)
        y_next = np.roll(y, -1)
        self._area_m2 = float(0.5 * abs(np.sum(x * y_next - x_next * y)))
        if self._area_m2 <= 0.0:
            raise ValueError("Polygon vertices must enclose a non-zero area")

    @property
    def area_m2(self) -> float:
        return self._area_m2

    def contains(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """Vectorized ray-casting point-in-polygon check (works for convex & concave polygons)."""
        px = np.asarray(x, dtype=np.float64)
        py = np.asarray(y, dtype=np.float64)
        orig_shape = np.broadcast(px, py).shape
        px_f = np.broadcast_to(px, orig_shape).ravel()
        py_f = np.broadcast_to(py, orig_shape).ravel()

        vx = self.vertices[:, 0]
        vy = self.vertices[:, 1]
        vx_next = np.roll(vx, -1)
        vy_next = np.roll(vy, -1)

        inside = np.zeros(px_f.shape, dtype=bool)
        for xi, yi, xj, yj in zip(vx, vy, vx_next, vy_next):
            cond_y = (yi > py_f) != (yj > py_f)
            if not np.any(cond_y):
                continue
            denom = yj - yi
            x_intersect = xi + (py_f[cond_y] - yi) * (xj - xi) / denom
            crosses = px_f[cond_y] < x_intersect
            inside[cond_y] ^= crosses

        return inside.reshape(orig_shape)

    def sample(
        self, rng: np.random.Generator, size: Optional[int] = None
    ) -> np.ndarray:
        n = 1 if size is None else int(size)
        collected_x = []
        collected_y = []
        remaining = n
        while remaining > 0:
            batch = max(32, int(2.5 * remaining))
            cx = rng.uniform(self._x_min, self._x_max, size=batch)
            cy = rng.uniform(self._y_min, self._y_max, size=batch)
            mask = self.contains(cx, cy)
            if np.any(mask):
                take = min(remaining, int(np.sum(mask)))
                collected_x.append(cx[mask][:take])
                collected_y.append(cy[mask][:take])
                remaining -= take

        xy = np.column_stack([np.concatenate(collected_x), np.concatenate(collected_y)])
        return xy[0] if size is None else xy


# =====================================================================
# Earth Geometry Abstraction (Flat Earth now, Round/Ellipsoidal later)
# =====================================================================

class EarthGeometry(Protocol):
    def surface_point(self, xy: np.ndarray) -> np.ndarray:
        """Maps 2D ground coordinates (x, y) to 3D CLF impact position (m)."""
        ...

    def local_to_clf_direction(
        self, xy: np.ndarray, zenith: float, azimuth: float
    ) -> np.ndarray:
        """Maps local zenith and azimuth (rad) to downward CLF propagation unit vector."""
        ...

    def build_segment_geometry(
        self,
        impact_v: np.ndarray,
        track_uv: np.ndarray,
        zenith: float,
        atmosphere: Atmosphere,
        dx_step: float,
    ) -> Dict[str, np.ndarray]:
        """Builds grammage-stepped track segment geometry arrays."""
        ...


@dataclass
class FlatEarthGeometry:
    """
    Flat-earth approximation for lightweight air shower generation.
    Structured behind the EarthGeometry protocol so a curved/ellipsoidal Earth
    implementation can be swapped in later without changing AirShowerGenerator.
    """
    ground_altitude_m: float = 1400.0
    top_of_atmosphere_m: float = 50000.0

    def __post_init__(self):
        self.ground_altitude_m = float(self.ground_altitude_m)
        self.top_of_atmosphere_m = float(self.top_of_atmosphere_m)
        if self.top_of_atmosphere_m <= self.ground_altitude_m:
            raise ValueError(
                f"top_of_atmosphere_m ({self.top_of_atmosphere_m}) must exceed "
                f"ground_altitude_m ({self.ground_altitude_m})"
            )

    def surface_point(self, xy: np.ndarray) -> np.ndarray:
        return np.array([float(xy[0]), float(xy[1]), self.ground_altitude_m], dtype=np.float64)

    def local_to_clf_direction(
        self, xy: np.ndarray, zenith: float, azimuth: float
    ) -> np.ndarray:
        """
        Downward propagation unit vector in CLF coordinates (matching airshower.c:168-170):
            track_uv = [sin(zenith) * cos(azimuth), sin(zenith) * sin(azimuth), -cos(zenith)]
        """
        sin_z = np.sin(zenith)
        return np.array(
            [sin_z * np.cos(azimuth), sin_z * np.sin(azimuth), -np.cos(zenith)],
            dtype=np.float64,
        )

    def build_segment_geometry(
        self,
        impact_v: np.ndarray,
        track_uv: np.ndarray,
        zenith: float,
        atmosphere: Atmosphere,
        dx_step: float,
    ) -> Dict[str, np.ndarray]:
        """
        Steps along the shower track from `top_of_atmosphere_m` down to `impact_v[2]`
        in slant-depth increments of `dx_step` (g/cm^2) using vectorized inverse
        grammage lookup on `atmosphere`.
        """
        cos_zen = max(-float(track_uv[2]), 1.0e-6)
        h_top = self.top_of_atmosphere_m
        h_ground = float(impact_v[2])

        x_top = float(atmosphere.get_grammage(h_top)) / cos_zen
        x_ground = float(atmosphere.get_grammage(h_ground)) / cos_zen

        x_edges = np.arange(x_top, x_ground, float(dx_step), dtype=np.float64)
        if x_edges.size == 0 or (x_ground - x_edges[-1]) > 1.0e-6:
            x_edges = np.append(x_edges, x_ground)
        else:
            x_edges[-1] = x_ground

        x_mid = 0.5 * (x_edges[:-1] + x_edges[1:])
        dxseg = np.diff(x_edges)

        h_edges = np.asarray(atmosphere.get_altitude_from_grammage(x_edges * cos_zen), dtype=np.float64)
        h_edges[0] = h_top
        h_edges[-1] = h_ground

        h_mid = np.asarray(atmosphere.get_altitude_from_grammage(x_mid * cos_zen), dtype=np.float64)
        h_mid = np.clip(h_mid, h_edges[1:], h_edges[:-1])

        # Distance along track from each edge down to ground impact
        dist_to_impact = (h_edges - h_ground) / cos_zen
        positions = impact_v[np.newaxis, :] - dist_to_impact[:-1, np.newaxis] * track_uv[np.newaxis, :]
        dlseg = (h_edges[:-1] - h_edges[1:]) / cos_zen
        dlmid = (h_edges[:-1] - h_mid) / cos_zen
        # Reference t = 0 at core ground impact (matching track.c:73)
        time_gen = -dist_to_impact[:-1] / SPEED_OF_LIGHT

        return {
            "positions": positions,
            "dlseg": dlseg,
            "dlmid": dlmid,
            "dxseg": dxseg,
            "slant_depths_mid": x_mid,
            "altitudes_mid": h_mid,
            "time_gen": time_gen,
        }


# =====================================================================
# Shower Profile Samplers (Auger (Xmax, L, R) now, Shower Library later)
# =====================================================================

class ProfileSampler(Protocol):
    def sample_profile(
        self,
        log_e: float,
        zenith: float,
        species: int,
        rng: np.random.Generator,
    ) -> GaisserHillasProfile:
        """Returns a GaisserHillasProfile for the given shower energy, zenith, and species."""
        ...


def _sample_truncated_normal(
    rng: np.random.Generator,
    mean: float,
    std: float,
    lo: float,
    hi: float,
) -> float:
    if std <= 0.0:
        return float(np.clip(mean, lo, hi))
    while True:
        draws = rng.normal(mean, std, size=16)
        valid = draws[(draws >= lo) & (draws <= hi)]
        if valid.size > 0:
            return float(valid[0])


@dataclass
class AugerLRProfileSampler:
    """
    Samples flat Xmax and truncated-Gaussian Auger (L, R) shape parameters,
    normalizing Nmax to match the exact requested primary energy using the
    legacy Nerling energy deposition model alpha_eff(s).
    """
    xmax_range: Tuple[float, float] = (500.0, 1000.0)
    l_mean: float = 225.0
    l_std: float = 12.0
    r_mean: float = 0.27
    r_std: float = 0.04
    l_bounds: Tuple[float, float] = (150.0, 350.0)
    r_bounds: Tuple[float, float] = (0.10, 0.55)
    dedx_model: int = 1
    invisible_energy_fraction: Union[float, Callable[[float], float]] = 0.0

    def __post_init__(self):
        if self.xmax_range[0] <= 0.0 or self.xmax_range[1] < self.xmax_range[0]:
            raise ValueError(f"Invalid xmax_range: {self.xmax_range}")
        if self.l_bounds[0] <= 0.0 or self.l_bounds[1] < self.l_bounds[0]:
            raise ValueError(f"Invalid l_bounds: {self.l_bounds}")
        if self.r_bounds[0] <= 0.0 or self.r_bounds[1] < self.r_bounds[0]:
            raise ValueError(f"Invalid r_bounds: {self.r_bounds}")

    def sample_profile(
        self,
        log_e: float,
        zenith: float,
        species: int,
        rng: np.random.Generator,
    ) -> GaisserHillasProfile:
        if self.xmax_range[1] > self.xmax_range[0]:
            xmax = float(rng.uniform(self.xmax_range[0], self.xmax_range[1]))
        else:
            xmax = float(self.xmax_range[0])

        L = _sample_truncated_normal(rng, self.l_mean, self.l_std, *self.l_bounds)
        R = _sample_truncated_normal(rng, self.r_mean, self.r_std, *self.r_bounds)

        return GaisserHillasProfile.from_auger_lr(
            xmax=xmax,
            L=L,
            R=R,
            energy_ev=10.0 ** float(log_e),
            dedx_model=self.dedx_model,
            invisible_energy_fraction=self.invisible_energy_fraction,
        )


# =====================================================================
# AirShowerGenerator (TrackSource Implementation)
# =====================================================================

class AirShowerGenerator:
    """
    Physical Monte Carlo TrackSource throwing cosmic-ray air showers onto a
    ground impact region with isotropic flat-detector directions (sin*cos zenith),
    configurable energy spectrum, grammage-stepped track geometry, and pluggable
    Gaisser-Hillas profile sampling (Auger (Xmax, L, R) by default).
    """

    def __init__(
        self,
        atmosphere: Atmosphere,
        impact_region: ImpactRegion,
        log_e: Union[float, Tuple[float, float]] = 19.0,
        spectral_index: Optional[float] = None,
        zenith_range_deg: Tuple[float, float] = (0.0, 60.0),
        azimuth_range_deg: Tuple[float, float] = (0.0, 360.0),
        profile_sampler: Optional[ProfileSampler] = None,
        earth: Optional[EarthGeometry] = None,
        species: int = 14,
        dx_step: float = 5.0,
        dedx_model: int = 1,
    ):
        if dx_step <= 0.0:
            raise ValueError(f"dx_step must be positive, got {dx_step}")

        z_min, z_max = float(zenith_range_deg[0]), float(zenith_range_deg[1])
        if not (0.0 <= z_min <= z_max < 90.0):
            raise ValueError(
                f"zenith_range_deg must satisfy 0 <= min <= max < 90, got {zenith_range_deg}"
            )

        az_min, az_max = float(azimuth_range_deg[0]), float(azimuth_range_deg[1])
        if az_max < az_min or (az_max - az_min) > 360.0 + 1e-9:
            raise ValueError(f"Invalid azimuth_range_deg: {azimuth_range_deg}")

        if isinstance(log_e, (int, float, np.floating, np.integer)):
            self.log_e_range = (float(log_e), float(log_e))
        else:
            lo, hi = float(log_e[0]), float(log_e[1])
            if hi < lo:
                raise ValueError(f"log_e range must satisfy lo <= hi, got {log_e}")
            self.log_e_range = (lo, hi)

        self.atmosphere = atmosphere
        self.impact_region = impact_region
        self.spectral_index = None if spectral_index is None else float(spectral_index)
        self.zenith_range_rad = (float(np.deg2rad(z_min)), float(np.deg2rad(z_max)))
        self.azimuth_range_rad = (float(np.deg2rad(az_min)), float(np.deg2rad(az_max)))
        self.profile_sampler: ProfileSampler = (
            AugerLRProfileSampler(dedx_model=dedx_model)
            if profile_sampler is None
            else profile_sampler
        )
        self.earth: EarthGeometry = FlatEarthGeometry() if earth is None else earth
        self.species = int(species)
        self.dx_step = float(dx_step)
        self.dedx_model = int(dedx_model)

    @property
    def thrown_solid_angle_sr(self) -> float:
        """Projected solid angle integral int sin(theta)*cos(theta) dtheta dphi in sr."""
        z_min, z_max = self.zenith_range_rad
        dphi = self.azimuth_range_rad[1] - self.azimuth_range_rad[0]
        return float(0.5 * dphi * (np.sin(z_max) ** 2 - np.sin(z_min) ** 2))

    @property
    def thrown_aperture_m2_sr(self) -> float:
        """Thrown geometric exposure A * Omega_proj in m^2 * sr."""
        return float(self.impact_region.area_m2 * self.thrown_solid_angle_sr)

    def _sample_log_e(self, rng: np.random.Generator) -> float:
        lo, hi = self.log_e_range
        if hi == lo:
            return lo
        u = float(rng.random())
        if self.spectral_index is None or abs(self.spectral_index - 1.0) < 1.0e-12:
            return lo + u * (hi - lo)
        # Power-law dN/dE ~ E^(-gamma), g = 1 - gamma, shifted by `lo` to avoid underflow
        g = 1.0 - self.spectral_index
        span = 10.0 ** (g * (hi - lo)) - 1.0
        return float(lo + np.log10(1.0 + u * span) / g)

    def _sample_direction(self, rng: np.random.Generator) -> Tuple[float, float]:
        """Samples isotropic flat-detector direction: p(theta) ~ sin(theta) * cos(theta)."""
        z_min, z_max = self.zenith_range_rad
        if z_max == z_min:
            zenith = z_min
        else:
            cos2_min = np.cos(z_max) ** 2
            cos2_max = np.cos(z_min) ** 2
            cos2_q = cos2_min + float(rng.random()) * (cos2_max - cos2_min)
            zenith = float(np.arccos(np.sqrt(np.clip(cos2_q, 0.0, 1.0))))

        az_min, az_max = self.azimuth_range_rad
        azimuth = az_min if az_max == az_min else float(rng.uniform(az_min, az_max))
        return zenith, azimuth

    def generate_event(self, rng: np.random.Generator, timestamp: float) -> Track:
        """Generates a physical, grammage-stepped Track satisfying the TrackSource protocol."""
        log_e = self._sample_log_e(rng)
        xy = self.impact_region.sample(rng)
        zenith, azimuth = self._sample_direction(rng)

        impact_v = self.earth.surface_point(xy)
        track_uv = self.earth.local_to_clf_direction(xy, zenith, azimuth)

        geom = self.earth.build_segment_geometry(
            impact_v=impact_v,
            track_uv=track_uv,
            zenith=zenith,
            atmosphere=self.atmosphere,
            dx_step=self.dx_step,
        )

        profile = self.profile_sampler.sample_profile(log_e, zenith, self.species, rng)

        x_mid = geom["slant_depths_mid"]
        dxseg = geom["dxseg"]
        nseg = len(dxseg)

        age = shower_age(x_mid, profile.xmax)
        nch = profile.evaluate_particles(x_mid)
        dedep = dxseg * nch * nerling_alpha_eff(age, dedx_model=self.dedx_model)
        rho_mid = self.atmosphere.get_density(geom["altitudes_mid"])
        molrad = get_moliere_radius(rho_mid)

        return Track(
            species=self.species,
            log_e=log_e,
            zenith=zenith,
            impact_v=impact_v,
            track_uv=track_uv,
            nseg=nseg,
            positions=geom["positions"],
            time_gen=geom["time_gen"],
            dlseg=geom["dlseg"],
            dedep=dedep,
            age=age,
            dlmid=geom["dlmid"],
            dxseg=dxseg,
            nch=nch,
            molrad=molrad,
            nfl=np.zeros((nseg, 1), dtype=np.float64),
            pcv=np.zeros((nseg, 1), dtype=np.float64),
            ncv=np.zeros((nseg, 1), dtype=np.float64),
            xmax=profile.xmax,
            profile=profile,
        )
