from dataclasses import dataclass
from typing import Any, Optional, Protocol, Sequence, Tuple, Union
import numpy as np
import awkward as ak
from scipy.spatial.transform import Rotation

from trumpy.camera import OpticalThroughput
from trumpy.telescope import (
    SPEED_OF_LIGHT,
    apply_e_vs_rp_cut,
    get_observed_track_origin,
    get_psi_angle,
    get_rp_vector,
    get_sdpn_vector,
)
from trumpy.track import ObservedTrack, Track


# =====================================================================
# Geometry Helpers & LightweightSiteGeometry
# =====================================================================

def _build_camera_frame(azimuth_rad: float, elevation_rad: float) -> Tuple[np.ndarray, np.ndarray]:
    """
    Constructs a mirror's unit pointing vector and 3x3 site-to-camera frame matrix
    rows = [axis_x, axis_y, axis_z]:
      - axis_z: optical axis pointing at (azimuth_rad, elevation_rad)
      - axis_x: horizontal unit vector in the direction of increasing azimuth
      - axis_y: local up unit vector in the direction of increasing elevation

    For a ray direction unit vector u in site coords, transforming u_cam = frame @ u
    yields spherical camera angles:
      theta_x = atan2(u_cam[0], u_cam[2])  (horizontal offset, positive = +azimuth)
      theta_y = arcsin(u_cam[1])           (vertical offset, positive = +elevation)
    """
    ca, sa = np.cos(azimuth_rad), np.sin(azimuth_rad)
    ce, se = np.cos(elevation_rad), np.sin(elevation_rad)

    axis_z = np.array([ce * ca, ce * sa, se], dtype=np.float64)
    axis_x = np.array([-sa, ca, 0.0], dtype=np.float64)
    axis_y = np.array([-se * ca, -se * sa, ce], dtype=np.float64)
    frame = np.vstack([axis_x, axis_y, axis_z])
    return axis_z, frame


@dataclass
class LightweightSiteGeometry:
    """
    Geometry for a lightweight fluorescence/Cherenkov site supporting either:
      - A single wide rectangular angular acceptance window (`from_single_aperture`)
      - Multiple independent square-ish mirrors that may overlap (`from_mirror_ring`)
    """
    mirror_centers: np.ndarray          # shape (M, 3) in site coordinates (m)
    mirror_pointing: np.ndarray         # shape (M, 3) unit optical axes in site coordinates
    camera_rotations: np.ndarray        # shape (M, 3, 3) site-to-camera frames [x, y, z]
    mirror_areas: np.ndarray            # shape (M,) collecting area (m^2)
    fov_x: np.ndarray                   # shape (M, 2) [min_rad, max_rad] horizontal acceptance
    fov_y: np.ndarray                   # shape (M, 2) [min_rad, max_rad] vertical acceptance
    local_vsite: np.ndarray             # shape (3,) site origin in CLF coordinates (m)
    site2clf: np.ndarray                # shape (3, 3) site-to-CLF rotation matrix
    use_cos_theta: bool = True          # apply cos(theta) foreshortening to mirror area

    def __post_init__(self):
        self.mirror_centers = np.atleast_2d(np.asarray(self.mirror_centers, dtype=np.float64))
        self.mirror_pointing = np.atleast_2d(np.asarray(self.mirror_pointing, dtype=np.float64))
        self.camera_rotations = np.asarray(self.camera_rotations, dtype=np.float64)
        self.mirror_areas = np.atleast_1d(np.asarray(self.mirror_areas, dtype=np.float64))
        self.fov_x = np.atleast_2d(np.asarray(self.fov_x, dtype=np.float64))
        self.fov_y = np.atleast_2d(np.asarray(self.fov_y, dtype=np.float64))
        self.local_vsite = np.asarray(self.local_vsite, dtype=np.float64)
        self.site2clf = np.asarray(self.site2clf, dtype=np.float64)

        n_mir = self.mirror_centers.shape[0]
        if self.camera_rotations.ndim == 2:
            self.camera_rotations = self.camera_rotations[np.newaxis, :, :]
        if self.fov_x.shape == (1, 2) and n_mir > 1:
            self.fov_x = np.broadcast_to(self.fov_x, (n_mir, 2)).copy()
        if self.fov_y.shape == (1, 2) and n_mir > 1:
            self.fov_y = np.broadcast_to(self.fov_y, (n_mir, 2)).copy()
        if self.mirror_areas.shape == (1,) and n_mir > 1:
            self.mirror_areas = np.broadcast_to(self.mirror_areas, (n_mir,)).copy()

    @property
    def n_mirrors(self) -> int:
        return self.mirror_centers.shape[0]

    @classmethod
    def from_single_aperture(
        cls,
        site_position: Sequence[float],
        az_range_deg: Tuple[float, float] = (0.0, 360.0),
        el_range_deg: Tuple[float, float] = (3.0, 33.0),
        mirror_area_m2: Optional[float] = None,
        mirror_diameter_m: float = 3.3,
        site2clf: Optional[np.ndarray] = None,
        use_cos_theta: bool = False,
    ) -> "LightweightSiteGeometry":
        """
        Defines a single rectangular angular acceptance window in site azimuth & elevation.

        Parameters
        ----------
        site_position : (3,) site coordinates in CLF frame (m).
        az_range_deg : (az_min_deg, az_max_deg) azimuth range in degrees
            (0 = +x East, 90 = +y North, 180 = -x West). Span up to 360 deg supported.
        el_range_deg : (el_min_deg, el_max_deg) elevation range in degrees above horizon.
        mirror_area_m2 : optional effective collecting area in m^2 (overrides mirror_diameter_m).
        mirror_diameter_m : circular mirror diameter in m used if mirror_area_m2 is None.
        use_cos_theta : bool, default False (constant effective area across wide acceptance).
        """
        az_min, az_max = float(az_range_deg[0]), float(az_range_deg[1])
        el_min, el_max = float(el_range_deg[0]), float(el_range_deg[1])
        az_span = az_max - az_min
        if az_span <= 0.0 or az_span > 360.0 + 1e-9:
            raise ValueError(f"az_range_deg span must be in (0, 360], got {az_range_deg}")
        if el_max <= el_min:
            raise ValueError(f"el_range_deg must satisfy el_min < el_max, got {el_range_deg}")

        # Anchor camera frame on the horizon at the center azimuth so
        # theta_x == wrapped(az - az_center) and theta_y == exact elevation
        az_center_rad = np.deg2rad(0.5 * (az_min + az_max))
        pointing, frame = _build_camera_frame(az_center_rad, 0.0)
        half_az_rad = np.deg2rad(0.5 * az_span)

        area = (
            float(mirror_area_m2)
            if mirror_area_m2 is not None
            else float(np.pi * (mirror_diameter_m ** 2) / 4.0)
        )

        return cls(
            mirror_centers=np.zeros((1, 3), dtype=np.float64),
            mirror_pointing=pointing[np.newaxis, :],
            camera_rotations=frame[np.newaxis, :, :],
            mirror_areas=np.array([area], dtype=np.float64),
            fov_x=np.array([[-half_az_rad, half_az_rad]], dtype=np.float64),
            fov_y=np.array([[np.deg2rad(el_min), np.deg2rad(el_max)]], dtype=np.float64),
            local_vsite=np.asarray(site_position, dtype=np.float64),
            site2clf=np.eye(3, dtype=np.float64) if site2clf is None else np.asarray(site2clf, dtype=np.float64),
            use_cos_theta=use_cos_theta,
        )

    @classmethod
    def from_mirror_ring(
        cls,
        site_position: Sequence[float],
        azimuths_deg: Sequence[float],
        elevations_deg: Union[float, Sequence[float]],
        fov_x_deg: Union[float, Sequence[float]] = 18.0,
        fov_y_deg: Union[float, Sequence[float]] = 15.5,
        mirror_diameter_m: Union[float, Sequence[float]] = 3.3,
        mirror_areas_m2: Optional[Sequence[float]] = None,
        mirror_centers: Optional[np.ndarray] = None,
        site2clf: Optional[np.ndarray] = None,
        use_cos_theta: bool = True,
    ) -> "LightweightSiteGeometry":
        """
        Defines M independent square-ish mirrors around a site.
        Mirrors may overlap in FOV; each mirror observes the full photon flux independently.

        Parameters
        ----------
        site_position : (3,) site position in CLF coordinates (m).
        azimuths_deg : (M,) mirror optical-axis azimuths (deg, 0=+x, 90=+y, 180=-x).
        elevations_deg : float or (M,) mirror optical-axis elevations (deg).
        fov_x_deg : float or (M,) full horizontal FOV width per mirror (deg).
        fov_y_deg : float or (M,) full vertical FOV height per mirror (deg).
        mirror_diameter_m : float or (M,) mirror diameters (m), used if mirror_areas_m2 is None.
        mirror_areas_m2 : optional (M,) mirror areas (m^2).
        mirror_centers : optional (M, 3) mirror offsets in site coords (defaults to origin).
        use_cos_theta : bool, default True (physical cos(theta) area foreshortening).
        """
        az = np.atleast_1d(np.asarray(azimuths_deg, dtype=np.float64))
        n_mir = len(az)
        el = np.broadcast_to(np.asarray(elevations_deg, dtype=np.float64), (n_mir,))
        fx = np.broadcast_to(np.asarray(fov_x_deg, dtype=np.float64), (n_mir,))
        fy = np.broadcast_to(np.asarray(fov_y_deg, dtype=np.float64), (n_mir,))

        pointings = np.empty((n_mir, 3), dtype=np.float64)
        frames = np.empty((n_mir, 3, 3), dtype=np.float64)
        for m in range(n_mir):
            pointings[m], frames[m] = _build_camera_frame(np.deg2rad(az[m]), np.deg2rad(el[m]))

        if mirror_areas_m2 is not None:
            areas = np.broadcast_to(np.asarray(mirror_areas_m2, dtype=np.float64), (n_mir,)).copy()
        else:
            diams = np.broadcast_to(np.asarray(mirror_diameter_m, dtype=np.float64), (n_mir,))
            areas = np.pi * (diams ** 2) / 4.0

        centers = (
            np.zeros((n_mir, 3), dtype=np.float64)
            if mirror_centers is None
            else np.asarray(mirror_centers, dtype=np.float64)
        )
        half_fx = np.deg2rad(0.5 * fx)
        half_fy = np.deg2rad(0.5 * fy)
        fov_x = np.column_stack([-half_fx, half_fx])
        fov_y = np.column_stack([-half_fy, half_fy])

        return cls(
            mirror_centers=centers,
            mirror_pointing=pointings,
            camera_rotations=frames,
            mirror_areas=areas,
            fov_x=fov_x,
            fov_y=fov_y,
            local_vsite=np.asarray(site_position, dtype=np.float64),
            site2clf=np.eye(3, dtype=np.float64) if site2clf is None else np.asarray(site2clf, dtype=np.float64),
            use_cos_theta=use_cos_theta,
        )


# =====================================================================
# Linear-Pixel Projection Data Structures
# =====================================================================

@dataclass
class MirrorPixelTrack:
    """1D linear-pixel projection of a shower track onto a single mirror/aperture."""
    mirror_id: int
    n_pixels: int
    pixel_size_rad: float
    chi_edges: np.ndarray           # shape (n_pixels + 1,) SDP angles (rad)
    chi_centers: np.ndarray         # shape (n_pixels,) SDP pixel centers (rad)
    theta_x: np.ndarray             # shape (n_pixels,) camera horizontal angle (rad)
    theta_y: np.ndarray             # shape (n_pixels,) camera vertical angle (rad)
    pe_fl: np.ndarray               # shape (n_pixels,) expected fluorescence PEs
    pe_cv_dir: np.ndarray           # shape (n_pixels,) expected direct Cherenkov PEs
    pe_cv_mie: np.ndarray           # shape (n_pixels,) expected Mie-scattered Cherenkov PEs
    pe_cv_ray: np.ndarray           # shape (n_pixels,) expected Rayleigh-scattered Cherenkov PEs
    pe_total: np.ndarray            # shape (n_pixels,) total expected PEs
    t_start_ns: np.ndarray          # shape (n_pixels,) arrival time at leading pixel edge (ns)
    t_end_ns: np.ndarray            # shape (n_pixels,) arrival time at trailing pixel edge (ns)
    t_mean_ns: np.ndarray           # shape (n_pixels,) PE-weighted mean arrival time (ns)
    dt_ns: np.ndarray               # shape (n_pixels,) pixel transit/dwell time (ns)


@dataclass
class LinearPixelResponse:
    """Collection of per-mirror linear-pixel projections for an observed shower track."""
    observed_track: ObservedTrack
    mirrors: list[MirrorPixelTrack]


# =====================================================================
# Pluggable Photon-Flux Triggers
# =====================================================================

def longest_contiguous_run(mask: np.ndarray) -> int:
    """Returns the length of the longest contiguous run of True values in a 1D boolean array."""
    m = np.asarray(mask, dtype=bool)
    if m.size == 0 or not np.any(m):
        return 0
    padded = np.concatenate(([False], m, [False]))
    changes = np.diff(padded.astype(np.int8))
    starts = np.flatnonzero(changes == 1)
    ends = np.flatnonzero(changes == -1)
    return int(np.max(ends - starts))


def nsb_rate_from_sky_brightness(
    sky_ph_m2_sr_ns: float,
    effective_area_m2: float,
    pixel_size_rad: float,
    avg_efficiency: float = 0.20,
) -> float:
    """
    Converts physical night-sky background photon radiance to photoelectron rate in MHz
    for a square pixel of angular width `pixel_size_rad` (solid angle = pixel_size_rad^2).

    Note: 1 PE / ns == 1000 MHz.
    """
    solid_angle_sr = float(pixel_size_rad) ** 2
    pe_per_ns = sky_ph_m2_sr_ns * effective_area_m2 * solid_angle_sr * avg_efficiency
    return float(pe_per_ns * 1000.0)


class PixelTrigger(Protocol):
    def evaluate(
        self, response: LinearPixelResponse, rng: np.random.Generator
    ) -> Tuple[ak.Array, bool]:
        """Evaluates trigger condition on a LinearPixelResponse and returns (readout, is_triggered)."""
        ...


@dataclass
class SNRContiguousTrigger:
    """
    Photon-flux trigger comparing each linear pixel's signal against Night-Sky Background (NSB)
    fluctuations integrated over the pixel's transit/gate time, requiring a minimum number
    of contiguous (or total) pixels above `snr_threshold`.
    """
    snr_threshold: float = 5.0
    min_pixels: int = 5
    require_contiguous: bool = True
    nsb_rate_mhz: float = 9.0
    min_gate_ns: float = 100.0
    fixed_gate_ns: Optional[float] = None
    apply_poisson: bool = True
    min_triggered_mirrors: int = 1

    def evaluate(
        self, response: LinearPixelResponse, rng: np.random.Generator
    ) -> Tuple[ak.Array, bool]:
        mirror_records = []
        n_triggered_mirrors = 0

        # MHz = 1e6 / s = 1e-3 / ns
        nsb_per_ns = self.nsb_rate_mhz * 1.0e-3

        for mp in response.mirrors:
            if self.fixed_gate_ns is not None:
                gate_ns = np.full(mp.n_pixels, float(self.fixed_gate_ns), dtype=np.float64)
            else:
                gate_ns = np.maximum(mp.dt_ns, self.min_gate_ns)

            bg_mean = np.clip(nsb_per_ns * gate_ns, 0.0, None)
            sig_mean = np.clip(mp.pe_total, 0.0, None)

            if self.apply_poisson:
                sig_obs = rng.poisson(sig_mean).astype(np.float64)
                bg_obs = rng.poisson(bg_mean).astype(np.float64)
                pe_excess = sig_obs + (bg_obs - bg_mean)
            else:
                pe_excess = sig_mean

            safe_sigma = np.where(bg_mean > 0.0, np.sqrt(bg_mean), 1.0)
            snr = np.where(
                bg_mean > 0.0,
                pe_excess / safe_sigma,
                np.where(pe_excess > 0.0, np.inf, 0.0),
            )
            pix_trig = snr >= self.snr_threshold

            n_run = longest_contiguous_run(pix_trig) if self.require_contiguous else int(np.sum(pix_trig))
            mir_trig = n_run >= self.min_pixels
            if mir_trig:
                n_triggered_mirrors += 1

            mirror_records.append(
                {
                    "mirror_id": int(mp.mirror_id),
                    "mirror_triggered": bool(mir_trig),
                    "n_pixels": int(mp.n_pixels),
                    "n_triggered_pixels": int(np.sum(pix_trig)),
                    "longest_run": int(longest_contiguous_run(pix_trig)),
                    "pixel_id": np.arange(mp.n_pixels, dtype=np.int64).tolist(),
                    "chi_rad": mp.chi_centers.tolist(),
                    "theta_x_rad": mp.theta_x.tolist(),
                    "theta_y_rad": mp.theta_y.tolist(),
                    "pe_fl": mp.pe_fl.tolist(),
                    "pe_cv_dir": mp.pe_cv_dir.tolist(),
                    "pe_cv_mie": mp.pe_cv_mie.tolist(),
                    "pe_cv_ray": mp.pe_cv_ray.tolist(),
                    "pe_total": mp.pe_total.tolist(),
                    "pe_observed": pe_excess.tolist(),
                    "bg_mean_pe": bg_mean.tolist(),
                    "snr": snr.tolist(),
                    "t_mean_ns": mp.t_mean_ns.tolist(),
                    "dt_ns": mp.dt_ns.tolist(),
                    "gate_ns": gate_ns.tolist(),
                    "pixel_triggered": pix_trig.tolist(),
                }
            )

        is_triggered = n_triggered_mirrors >= self.min_triggered_mirrors
        readout = ak.from_iter(mirror_records) if mirror_records else ak.Array([])
        return readout, is_triggered


@dataclass
class PEThresholdTrigger:
    """
    Simple photon-flux trigger requiring at least `min_pixels` pixels (contiguous or total)
    above `min_pe_per_pixel`, plus an optional minimum total PE count per mirror.
    """
    min_pe_per_pixel: float = 20.0
    min_pixels: int = 5
    require_contiguous: bool = True
    min_total_pe: float = 0.0
    apply_poisson: bool = True
    min_triggered_mirrors: int = 1

    def evaluate(
        self, response: LinearPixelResponse, rng: np.random.Generator
    ) -> Tuple[ak.Array, bool]:
        mirror_records = []
        n_triggered_mirrors = 0

        for mp in response.mirrors:
            sig_mean = np.clip(mp.pe_total, 0.0, None)
            pe_obs = (
                rng.poisson(sig_mean).astype(np.float64)
                if self.apply_poisson
                else sig_mean
            )
            pix_trig = pe_obs >= self.min_pe_per_pixel
            n_run = longest_contiguous_run(pix_trig) if self.require_contiguous else int(np.sum(pix_trig))
            mir_trig = (n_run >= self.min_pixels) and (float(np.sum(pe_obs)) >= self.min_total_pe)
            if mir_trig:
                n_triggered_mirrors += 1

            mirror_records.append(
                {
                    "mirror_id": int(mp.mirror_id),
                    "mirror_triggered": bool(mir_trig),
                    "n_pixels": int(mp.n_pixels),
                    "n_triggered_pixels": int(np.sum(pix_trig)),
                    "longest_run": int(longest_contiguous_run(pix_trig)),
                    "pixel_id": np.arange(mp.n_pixels, dtype=np.int64).tolist(),
                    "chi_rad": mp.chi_centers.tolist(),
                    "theta_x_rad": mp.theta_x.tolist(),
                    "theta_y_rad": mp.theta_y.tolist(),
                    "pe_fl": mp.pe_fl.tolist(),
                    "pe_cv_dir": mp.pe_cv_dir.tolist(),
                    "pe_cv_mie": mp.pe_cv_mie.tolist(),
                    "pe_cv_ray": mp.pe_cv_ray.tolist(),
                    "pe_total": mp.pe_total.tolist(),
                    "pe_observed": pe_obs.tolist(),
                    "t_mean_ns": mp.t_mean_ns.tolist(),
                    "dt_ns": mp.dt_ns.tolist(),
                    "pixel_triggered": pix_trig.tolist(),
                }
            )

        is_triggered = n_triggered_mirrors >= self.min_triggered_mirrors
        readout = ak.from_iter(mirror_records) if mirror_records else ak.Array([])
        return readout, is_triggered


# =====================================================================
# LightweightSite (Experiment Protocol Implementation)
# =====================================================================

class LightweightSite:
    """
    Lightweight detector site implementing Simulation's Experiment protocol without
    Monte Carlo ray tracing or FADC electronics modeling.

    Projects fluorescence and Cherenkov track light onto 1D linear pixels along the
    shower-detector plane inside each mirror's rectangular angular acceptance and
    evaluates a pluggable photon-flux trigger.
    """

    def __init__(
        self,
        site_id: int,
        geometry: LightweightSiteGeometry,
        wavelength_bands: np.ndarray,
        throughput: Optional[OpticalThroughput] = None,
        pixel_size_deg: float = 1.0,
        trigger: Optional[PixelTrigger] = None,
        enable_evsrp_cut: bool = True,
        randomize_pixel_phase: bool = False,
    ):
        if pixel_size_deg <= 0.0:
            raise ValueError(f"pixel_size_deg must be positive, got {pixel_size_deg}")

        self.site_id = int(site_id)
        self.geometry = geometry
        self.wavelength_bands = np.atleast_1d(np.asarray(wavelength_bands, dtype=np.float64))
        self.throughput = (
            OpticalThroughput.default_ta(self.wavelength_bands)
            if throughput is None
            else throughput
        )
        self.reduct_factor = self.throughput.net_efficiency(self.n_mirrors)  # (M, W)
        self.pixel_size_deg = float(pixel_size_deg)
        self.pixel_size_rad = float(np.deg2rad(pixel_size_deg))
        self.trigger: PixelTrigger = (
            SNRContiguousTrigger() if trigger is None else trigger
        )
        self.enable_evsrp_cut = bool(enable_evsrp_cut)
        self.randomize_pixel_phase = bool(randomize_pixel_phase)

    @property
    def n_mirrors(self) -> int:
        return self.geometry.n_mirrors

    @property
    def mirror_centers(self) -> np.ndarray:
        """Mirror centers in global CLF coordinates: shape (n_mirrors, 3)."""
        rot_site2clf = Rotation.from_matrix(self.geometry.site2clf)
        return rot_site2clf.apply(self.geometry.mirror_centers) + self.geometry.local_vsite[np.newaxis, :]

    def passes_fast_cuts(self, track: Track) -> bool:
        """Evaluates fast E vs Rp geometric filter (applyEvsRpCut in fdsite.c)."""
        if not self.enable_evsrp_cut:
            return True
        rp, _ = get_rp_vector(
            self.geometry.local_vsite,
            self.geometry.mirror_centers,
            self.geometry.mirror_pointing,
            self.geometry.site2clf,
            track,
        )
        return apply_e_vs_rp_cut(track.log_e, rp)

    def _in_rectangular_fov(self, rv_unit: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Evaluates per-mirror rectangular angular FOV acceptance on segment-to-mirror
        unit vectors `rv_unit` of shape (M, N, 3) in site coordinates.

        Returns:
            (in_fov, theta_x, theta_y), each of shape (M, N)
        """
        # Rotate (M, N, 3) site vectors into each mirror's camera frame via (M, 3, 3)
        u_cam = np.einsum("mij,mnj->mni", self.geometry.camera_rotations, rv_unit)
        theta_x = np.arctan2(u_cam[:, :, 0], u_cam[:, :, 2])
        theta_y = np.arcsin(np.clip(u_cam[:, :, 1], -1.0, 1.0))

        eps = 1.0e-12
        in_x = (theta_x >= self.geometry.fov_x[:, 0:1] - eps) & (
            theta_x <= self.geometry.fov_x[:, 1:2] + eps
        )
        in_y = (theta_y >= self.geometry.fov_y[:, 0:1] - eps) & (
            theta_y <= self.geometry.fov_y[:, 1:2] + eps
        )
        return in_x & in_y, theta_x, theta_y

    def get_observed_track(
        self,
        track: Track,
        attenuated_fluorescence: Optional[np.ndarray] = None,
        transmission: Optional[np.ndarray] = None,
        atmosphere: Optional[Any] = None,
    ) -> ObservedTrack:
        """
        Computes site-frame geometry, rectangular per-mirror FOV culling, solid angles,
        and arriving fluorescence + direct/Mie/Rayleigh Cherenkov photon fluxes [M, N, W].
        """
        obt_local_vsite, obt_local_vmir, _ = get_observed_track_origin(
            self.geometry.local_vsite,
            self.geometry.mirror_centers,
            self.geometry.mirror_pointing,
            self.geometry.site2clf,
            track,
        )

        rot_clf2site = Rotation.from_matrix(self.geometry.site2clf).inv()
        uv_site = rot_clf2site.apply(track.track_uv)
        uv_norm = np.linalg.norm(uv_site)
        if uv_norm > 0.0:
            uv_site = uv_site / uv_norm

        rimp = rot_clf2site.apply(track.impact_v - obt_local_vsite)
        sv = rot_clf2site.apply(track.positions - obt_local_vsite)
        smv = sv + track.dlmid[:, np.newaxis] * uv_site[np.newaxis, :]
        snv = sv + track.dlseg[:, np.newaxis] * uv_site[np.newaxis, :]

        rp, rpv_site = get_rp_vector(
            self.geometry.local_vsite,
            self.geometry.mirror_centers,
            self.geometry.mirror_pointing,
            self.geometry.site2clf,
            track,
        )
        psi = get_psi_angle(
            self.geometry.local_vsite,
            self.geometry.mirror_centers,
            self.geometry.mirror_pointing,
            self.geometry.site2clf,
            track,
        )
        rp_norm = np.linalg.norm(rpv_site)
        rp_uv = rpv_site / rp_norm if rp_norm > 1e-12 else np.array([1.0, 0.0, 0.0])
        n_pln = get_sdpn_vector(rp_uv, uv_site)

        t_gen = track.time_gen + track.dlmid / SPEED_OF_LIGHT

        # Viewing angle at middle of each segment wrt Rp origin
        ms_norm = np.clip(np.linalg.norm(smv, axis=1, keepdims=True), 1e-12, None)
        ms_uv = -smv / ms_norm
        q_view = np.arccos(np.clip(ms_uv @ uv_site, -1.0, 1.0))

        # Vectorized mirror-to-segment geometry: shape (M, N, 3)
        rv = smv[np.newaxis, :, :] - obt_local_vmir[:, np.newaxis, :]
        dist = np.linalg.norm(rv, axis=2)
        rv_unit = rv / np.clip(dist[:, :, np.newaxis], 1e-12, None)

        cos_the = np.einsum("mni,mi->mn", rv_unit, self.geometry.mirror_pointing)

        # Angular extent dtheta of each segment as seen by each mirror
        t0 = sv[np.newaxis, :, :] - obt_local_vmir[:, np.newaxis, :]
        t1 = snv[np.newaxis, :, :] - obt_local_vmir[:, np.newaxis, :]
        t0_norm = np.clip(np.linalg.norm(t0, axis=2), 1e-12, None)
        t1_norm = np.clip(np.linalg.norm(t1, axis=2), 1e-12, None)
        cos_dtheta = np.clip(np.sum(t0 * t1, axis=2) / (t0_norm * t1_norm), -1.0, 1.0)
        dtheta = np.arccos(cos_dtheta)

        in_fov, _, _ = self._in_rectangular_fov(rv_unit)

        safe_dist_sq = np.clip(dist ** 2, 1.0, None)
        cos_factor = np.clip(cos_the, 0.0, None) if self.geometry.use_cos_theta else 1.0
        geo_factor = np.where(
            in_fov,
            cos_factor * self.geometry.mirror_areas[:, np.newaxis] / (4.0 * np.pi * safe_dist_sq),
            0.0,
        )

        # Arriving photon fluxes: shape (M, N, W)
        n_wl = len(self.wavelength_bands)
        if attenuated_fluorescence is not None:
            att_fl_mnw = np.swapaxes(attenuated_fluorescence, 0, 1)
            n_fl = att_fl_mnw * geo_factor[:, :, np.newaxis]
        elif transmission is not None:
            trans_mnw = np.swapaxes(transmission, 0, 1)
            n_fl = track.nfl[np.newaxis, :, :] * trans_mnw * geo_factor[:, :, np.newaxis]
        else:
            n_fl = track.nfl[np.newaxis, :, :] * geo_factor[:, :, np.newaxis]

        zeros_flux = np.zeros((self.n_mirrors, track.nseg, n_wl), dtype=np.float64)
        if atmosphere is not None and transmission is not None:
            trans_mnw = np.swapaxes(transmission, 0, 1)
            if (
                track.pcv.shape == (track.nseg, n_wl)
                and track.ncv.shape == (track.nseg, n_wl)
            ):
                pcv, ncv = track.pcv, track.ncv
            else:
                pcv, ncv = atmosphere.get_cherenkov_production(
                    track.positions,
                    track.track_uv,
                    track.dlseg,
                    track.dlmid,
                    track.dxseg,
                    track.age,
                    track.nch,
                    self.wavelength_bands,
                )

            cv_dir_src = np.zeros((track.nseg, n_wl), dtype=np.float64)
            beam_avg = np.zeros((track.nseg, n_wl), dtype=np.float64)
            if track.nseg > 1:
                cv_dir_src[:-1] = pcv[1:]
                beam_avg[:-1] = 0.5 * (ncv[1:] + ncv[:-1])

            fmie, fray = atmosphere.get_cherenkov_scatter_fractions(
                track.positions,
                track.track_uv,
                track.dlseg,
                track.dxseg,
                self.wavelength_bands,
            )
            cv_mie_src = beam_avg * fmie * (1.0 - fray)
            cv_ray_src = beam_avg * fray * (1.0 - fmie)

            alt_mid = track.midpoints[:, 2]
            pf_cer, pf_mie, pf_ray = atmosphere.get_cherenkov_phase_functions(
                alt_mid, track.age, q_view
            )

            omega = 4.0 * np.pi * geo_factor
            n_cv_dir = (
                cv_dir_src[np.newaxis, :, :]
                * trans_mnw
                * (omega * pf_cer[np.newaxis, :])[:, :, np.newaxis]
            )
            n_cv_mie = (
                cv_mie_src[np.newaxis, :, :]
                * trans_mnw
                * (omega * pf_mie[np.newaxis, :])[:, :, np.newaxis]
            )
            n_cv_ray = (
                cv_ray_src[np.newaxis, :, :]
                * trans_mnw
                * (omega * pf_ray[np.newaxis, :])[:, :, np.newaxis]
            )
        else:
            n_cv_dir = zeros_flux.copy()
            n_cv_mie = zeros_flux.copy()
            n_cv_ray = zeros_flux.copy()

        return ObservedTrack(
            site_id=self.site_id,
            rp=rp,
            psi=psi,
            rp_uv=rp_uv,
            n_pln=n_pln,
            q_view=q_view,
            distance=dist,
            n_fl=n_fl,
            n_cv_dir=n_cv_dir,
            n_cv_mie=n_cv_mie,
            n_cv_ray=n_cv_ray,
            uv=uv_site,
            rimp=rimp,
            local_vsite=obt_local_vsite,
            local_vmir=obt_local_vmir,
            t_gen=t_gen,
            cos_the=cos_the,
            geo_factor=geo_factor,
            dtheta=dtheta,
            in_fov=in_fov,
        )

    def project_to_pixels(
        self,
        track: Track,
        observed_track: ObservedTrack,
        rng: Optional[np.random.Generator] = None,
    ) -> LinearPixelResponse:
        """
        Projects each mirror's ObservedTrack light fluxes onto 1D linear pixels of angular
        width `self.pixel_size_rad` along the shower-detector plane (SDP).

        Each mirror is projected independently so overlapping mirror FOVs each receive
        their full photon flux (doubling, not splitting).
        """
        rot_clf2site = Rotation.from_matrix(self.geometry.site2clf).inv()
        uv_site = observed_track.uv
        sv = rot_clf2site.apply(track.positions - observed_track.local_vsite)
        snv = sv + track.dlseg[:, np.newaxis] * uv_site[np.newaxis, :]

        # Apply wavelength-dependent optical throughput -> PE per (mirror, segment)
        eff = self.reduct_factor[:, np.newaxis, :]  # (M, 1, W)
        seg_pe_fl = np.sum(observed_track.n_fl * eff, axis=2)
        seg_pe_dir = np.sum(observed_track.n_cv_dir * eff, axis=2)
        seg_pe_mie = np.sum(observed_track.n_cv_mie * eff, axis=2)
        seg_pe_ray = np.sum(observed_track.n_cv_ray * eff, axis=2)
        seg_pe_tot = seg_pe_fl + seg_pe_dir + seg_pe_mie + seg_pe_ray

        mirror_tracks: list[MirrorPixelTrack] = []

        for m in range(self.n_mirrors):
            in_fov_m = observed_track.in_fov[m]
            fov_idx = np.flatnonzero(in_fov_m)
            if fov_idx.size == 0:
                continue

            mir_pos = observed_track.local_vmir[m]
            v_top = sv - mir_pos[np.newaxis, :]      # (N, 3)
            v_bot = snv - mir_pos[np.newaxis, :]     # (N, 3)

            # Mirror-specific Rp vector perpendicular to shower direction uv_site
            rp_vec_m = v_top[0] - float(np.dot(v_top[0], uv_site)) * uv_site
            rp_m = float(np.linalg.norm(rp_vec_m))
            if rp_m < 1e-9:
                continue
            rp_hat_m = rp_vec_m / rp_m

            # Monotonic 1D SDP angle chi in (-pi/2, pi/2) for each segment's top & bottom
            ell_top = v_top @ uv_site
            ell_bot = v_bot @ uv_site
            chi_start = np.arctan2(ell_top, rp_m)
            chi_end = np.arctan2(ell_bot, rp_m)

            # Restrict to in-FOV segments with positive angular span
            c0 = chi_start[fov_idx]
            c1 = chi_end[fov_idx]
            dchi = c1 - c0
            valid_span = dchi > 1e-12
            if not np.any(valid_span):
                continue

            fov_idx = fov_idx[valid_span]
            c0 = c0[valid_span]
            c1 = c1[valid_span]
            dchi = dchi[valid_span]

            chi_min = float(np.min(c0))
            chi_max = float(np.max(c1))

            if self.randomize_pixel_phase and rng is not None:
                phase = float(rng.uniform(0.0, self.pixel_size_rad))
                grid_start = chi_min - phase
            else:
                grid_start = chi_min

            n_pix = max(1, int(np.ceil((chi_max - grid_start) / self.pixel_size_rad)))
            chi_edges = grid_start + np.arange(n_pix + 1, dtype=np.float64) * self.pixel_size_rad
            # Guard floating-point rounding at the trailing boundary so sum(f_ip) == 1
            if chi_edges[-1] < chi_max:
                chi_edges[-1] = chi_max
            chi_centers = 0.5 * (chi_edges[:-1] + chi_edges[1:])

            # Vectorized segment-to-pixel angular overlap matrix f[i, p] of shape (N_fov, N_pix)
            pix_lo = chi_edges[:-1][np.newaxis, :]   # (1, N_pix)
            pix_hi = chi_edges[1:][np.newaxis, :]    # (1, N_pix)
            overlap = np.maximum(
                0.0,
                np.minimum(c1[:, np.newaxis], pix_hi) - np.maximum(c0[:, np.newaxis], pix_lo),
            )
            f_ip = overlap / dchi[:, np.newaxis]     # (N_fov, N_pix), rows sum to 1.0

            pe_fl_p = seg_pe_fl[m, fov_idx] @ f_ip
            pe_dir_p = seg_pe_dir[m, fov_idx] @ f_ip
            pe_mie_p = seg_pe_mie[m, fov_idx] @ f_ip
            pe_ray_p = seg_pe_ray[m, fov_idx] @ f_ip
            pe_tot_p = seg_pe_tot[m, fov_idx] @ f_ip

            # Segment arrival times at mirror m (ns)
            dist_top = np.linalg.norm(v_top, axis=1)
            dist_bot = np.linalg.norm(v_bot, axis=1)
            t_arr_top = track.time_gen + dist_top / SPEED_OF_LIGHT
            t_arr_bot = track.time_gen + (track.dlseg + dist_bot) / SPEED_OF_LIGHT
            t_arr_mid = observed_track.t_gen + observed_track.distance[m] / SPEED_OF_LIGHT

            # Interpolate pixel edge arrival times from monotonic segment edges
            chi_nodes = np.concatenate([chi_start, [chi_end[-1]]])
            t_nodes = np.concatenate([t_arr_top, [t_arr_bot[-1]]])
            t_edges = np.interp(chi_edges, chi_nodes, t_nodes)
            t_start_p = t_edges[:-1]
            t_end_p = t_edges[1:]
            dt_p = np.maximum(t_end_p - t_start_p, 0.0)

            # PE-weighted mean arrival time per pixel (fallback to geometric midpoint if PE == 0)
            weighted_t = (seg_pe_tot[m, fov_idx] * t_arr_mid[fov_idx]) @ f_ip
            t_mid_geom = 0.5 * (t_start_p + t_end_p)
            safe_pe = np.where(pe_tot_p > 0.0, pe_tot_p, 1.0)
            t_mean_p = np.where(pe_tot_p > 0.0, weighted_t / safe_pe, t_mid_geom)

            # Project pixel centers back into mirror m's camera frame (theta_x, theta_y)
            v_pix_site = (
                np.cos(chi_centers)[:, np.newaxis] * rp_hat_m[np.newaxis, :]
                + np.sin(chi_centers)[:, np.newaxis] * uv_site[np.newaxis, :]
            )
            u_pix_cam = v_pix_site @ self.geometry.camera_rotations[m].T
            theta_x_p = np.arctan2(u_pix_cam[:, 0], u_pix_cam[:, 2])
            theta_y_p = np.arcsin(np.clip(u_pix_cam[:, 1], -1.0, 1.0))

            mirror_tracks.append(
                MirrorPixelTrack(
                    mirror_id=m,
                    n_pixels=n_pix,
                    pixel_size_rad=self.pixel_size_rad,
                    chi_edges=chi_edges,
                    chi_centers=chi_centers,
                    theta_x=theta_x_p,
                    theta_y=theta_y_p,
                    pe_fl=pe_fl_p,
                    pe_cv_dir=pe_dir_p,
                    pe_cv_mie=pe_mie_p,
                    pe_cv_ray=pe_ray_p,
                    pe_total=pe_tot_p,
                    t_start_ns=t_start_p,
                    t_end_ns=t_end_p,
                    t_mean_ns=t_mean_p,
                    dt_ns=dt_p,
                )
            )

        return LinearPixelResponse(
            observed_track=observed_track,
            mirrors=mirror_tracks,
        )

    def evaluate_trigger(
        self, response: LinearPixelResponse, rng: np.random.Generator
    ) -> Tuple[ak.Array, bool]:
        """Evaluates the configured photon-flux trigger on a LinearPixelResponse."""
        return self.trigger.evaluate(response, rng)

    # --- Experiment protocol adapters for Simulation.run() ---

    def trace_photons(
        self,
        track: Track,
        photons_at_mirrors: np.ndarray,
        rng: np.random.Generator,
        transmission: Optional[np.ndarray] = None,
        atmosphere: Optional[Any] = None,
    ) -> LinearPixelResponse:
        """
        Satisfies Experiment.trace_photons() for Simulation.run() by projecting
        attenuated fluorescence and Cherenkov light onto 1D linear pixels (no ray tracing).
        """
        observed_track = self.get_observed_track(
            track,
            attenuated_fluorescence=photons_at_mirrors,
            transmission=transmission,
            atmosphere=atmosphere,
        )
        return self.project_to_pixels(track, observed_track, rng=rng)

    def process_electronics(
        self,
        pe_times: LinearPixelResponse,
        rng: np.random.Generator,
    ) -> Tuple[ak.Array, bool]:
        """
        Satisfies Experiment.process_electronics() for Simulation.run() by evaluating
        the lightweight photon-flux trigger directly (no electronics/FADC modeling).
        """
        return self.evaluate_trigger(pe_times, rng)
