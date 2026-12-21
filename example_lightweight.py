import numpy as np

from trumpy.atmosphere import AerosolModel, Atmosphere, HydrostaticProfile
from trumpy.camera import OpticalThroughput
from trumpy.fluorescence import KakimotoYield, default_wavelength_bands
from trumpy.lightweight import (
    LightweightSite,
    LightweightSiteGeometry,
    SNRContiguousTrigger,
)
from trumpy.shower import GaisserHillasProfile, get_moliere_radius
from trumpy.simulation import Simulation
from trumpy.track import Track


class FixedTrialsSchedule:
    def __init__(self, n_trials: int):
        self.n_trials = n_trials

    def get_trials(self):
        for i in range(self.n_trials):
            yield i, float(i * 1000.0)


class VerticalShowerGenerator:
    def __init__(self, log_e: float, atmosphere: Atmosphere):
        self.log_e = log_e
        self.atmosphere = atmosphere
        self.gh = GaisserHillasProfile(
            x0=-75.8, xmax=773.2, nmax=6.692e9, lambda_inv=59.9
        )

    def generate_event(self, rng: np.random.Generator, timestamp: float) -> Track:
        nseg = 100
        impact = np.array([0.0, 0.0, 1400.0])
        uv = np.array([0.0, 0.0, -1.0])
        zenith = 0.0

        length = 10600.0
        distances = np.linspace(length, 0.0, nseg)
        positions = impact + distances[:, np.newaxis] * (-uv)
        dlseg = np.full(nseg, length / (nseg - 1))
        dlmid = 0.5 * dlseg

        altitudes = positions[:, 2]
        slant_depths = self.atmosphere.get_slant_depth(altitudes, zenith)
        safe_x = np.clip(slant_depths, 1e-3, None)
        dxseg = np.clip(np.gradient(slant_depths), 0.0, None)
        densities = self.atmosphere.get_density(altitudes + dlmid * uv[2])

        return Track(
            species=14,
            log_e=self.log_e,
            zenith=zenith,
            impact_v=impact,
            track_uv=uv,
            nseg=nseg,
            positions=positions,
            time_gen=np.linspace(0.0, length / 0.299792458, nseg),
            dlseg=dlseg,
            dedep=self.gh.evaluate_dedep(slant_depths) * dxseg,
            age=3.0 / (1.0 + 2.0 * self.gh.xmax / safe_x),
            dlmid=dlmid,
            dxseg=dxseg,
            nch=self.gh.evaluate_particles(slant_depths),
            molrad=get_moliere_radius(densities),
            nfl=np.zeros((nseg, 1)),
            pcv=np.zeros((nseg, 1)),
            ncv=np.zeros((nseg, 1)),
        )


def print_event_summary(label: str, results):
    print(f"\n=== {label} ===")
    print(f"Triggered events: {len(results)}")
    if len(results) == 0:
        return
    ro = results[0].readout
    for m in range(len(ro)):
        mir = ro[m]
        pe_fl = np.asarray(mir.pe_fl)
        pe_dir = np.asarray(mir.pe_cv_dir)
        pe_ray = np.asarray(mir.pe_cv_ray)
        pe_mie = np.asarray(mir.pe_cv_mie)
        snr = np.asarray(mir.snr)
        dt = np.asarray(mir.dt_ns)
        print(
            f"  Mirror {int(mir.mirror_id)}: triggered={bool(mir.mirror_triggered)}, "
            f"pixels={int(mir.n_pixels)}, trig_pix={int(mir.n_triggered_pixels)} "
            f"(longest_run={int(mir.longest_run)})"
        )
        print(
            f"    Total PEs -> fl={pe_fl.sum():.1f}, cv_dir={pe_dir.sum():.2f}, "
            f"cv_ray={pe_ray.sum():.1f}, cv_mie={pe_mie.sum():.1f}"
        )
        print(
            f"    Peak pixel SNR={snr.max():.1f}, median dwell dt={np.median(dt):.1f} ns"
        )


def main():
    wl = default_wavelength_bands()  # 50 bands of 5 nm from 252.5..497.5 nm
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )
    throughput = OpticalThroughput.default_ta(wl, camera_shadow_fraction=0.135)
    trigger = SNRContiguousTrigger(
        snr_threshold=5.0, min_pixels=5, nsb_rate_mhz=9.0, apply_poisson=True
    )

    # 1. Multi-mirror overlapping ring (two overlapping TA-like mirrors at az=175 and 185 deg)
    geom_ring = LightweightSiteGeometry.from_mirror_ring(
        site_position=(10000.0, 0.0, 1400.0),
        azimuths_deg=[175.0, 185.0],
        elevations_deg=[18.0, 18.0],
        fov_x_deg=18.0,
        fov_y_deg=15.5,
        mirror_diameter_m=3.3,
    )
    site_ring = LightweightSite(
        site_id=0,
        geometry=geom_ring,
        wavelength_bands=wl,
        throughput=throughput,
        pixel_size_deg=1.0,
        trigger=trigger,
    )
    sim_ring = Simulation(
        experiment=site_ring,
        atmosphere=atmos,
        source=VerticalShowerGenerator(log_e=19.0, atmosphere=atmos),
        schedule=FixedTrialsSchedule(n_trials=2),
        seed=1337,
    )
    print_event_summary("Overlapping 2-Mirror Ring (1 deg pixels)", sim_ring.run())

    # 2. Single wide rectangular acceptance (az 120..240 deg, el 3..33 deg, 0.5 deg pixels)
    geom_single = LightweightSiteGeometry.from_single_aperture(
        site_position=(10000.0, 0.0, 1400.0),
        az_range_deg=(120.0, 240.0),
        el_range_deg=(3.0, 33.0),
        mirror_diameter_m=3.3,
    )
    site_single = LightweightSite(
        site_id=1,
        geometry=geom_single,
        wavelength_bands=wl,
        throughput=throughput,
        pixel_size_deg=0.5,
        trigger=trigger,
    )
    sim_single = Simulation(
        experiment=site_single,
        atmosphere=atmos,
        source=VerticalShowerGenerator(log_e=19.0, atmosphere=atmos),
        schedule=FixedTrialsSchedule(n_trials=2),
        seed=1337,
    )
    print_event_summary("Single Rectangular Aperture (0.5 deg pixels)", sim_single.run())


if __name__ == "__main__":
    main()
