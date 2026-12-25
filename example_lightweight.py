import time
import numpy as np

from trumpy.atmosphere import AerosolModel, Atmosphere, HydrostaticProfile
from trumpy.camera import OpticalThroughput
from trumpy.fluorescence import KakimotoYield, default_wavelength_bands
from trumpy.generator import (
    AirShowerGenerator,
    AugerLRProfileSampler,
    CircleImpactRegion,
    FlatEarthGeometry,
)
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

    # 3. Monte Carlo throw with AirShowerGenerator (flat Xmax, sin*cos zenith, circle ground region)
    n_mc = 200
    mc_source = AirShowerGenerator(
        atmosphere=atmos,
        impact_region=CircleImpactRegion(center_xy=(0.0, 0.0), radius_m=15000.0),
        log_e=19.0,
        zenith_range_deg=(0.0, 60.0),
        profile_sampler=AugerLRProfileSampler(
            xmax_range=(550.0, 950.0),
            l_mean=225.0,
            l_std=12.0,
            r_mean=0.27,
            r_std=0.04,
            dedx_model=1,
            invisible_energy_fraction=0.0,
        ),
        earth=FlatEarthGeometry(ground_altitude_m=1400.0),
        dx_step=5.0,
    )
    site_mc = LightweightSite(
        site_id=2,
        geometry=geom_single,
        wavelength_bands=wl,
        throughput=throughput,
        pixel_size_deg=1.0,
        trigger=trigger,
    )
    sim_mc = Simulation(
        experiment=site_mc,
        atmosphere=atmos,
        source=mc_source,
        schedule=FixedTrialsSchedule(n_trials=n_mc),
        seed=2026,
    )
    t0 = time.perf_counter()
    mc_results = sim_mc.run()
    elapsed = time.perf_counter() - t0
    trig_frac = len(mc_results) / n_mc
    aperture_km2_sr = trig_frac * (mc_source.thrown_aperture_m2_sr * 1.0e-6)
    print(f"\n=== AirShowerGenerator MC Throw ({n_mc} trials, logE=19.0, flat Xmax 550..950) ===")
    print(
        f"  Triggered: {len(mc_results)}/{n_mc} ({100.0 * trig_frac:.1f}%), "
        f"estimated A*Omega = {aperture_km2_sr:.1f} km^2 sr "
        f"({1000.0 * elapsed / n_mc:.2f} ms/trial)"
    )
    if len(mc_results) > 0:
        xm = np.asarray(mc_results.xmax)
        zn = np.rad2deg(np.asarray(mc_results.zenith))
        print(
            f"  Triggered Xmax range: {xm.min():.1f}..{xm.max():.1f} g/cm^2; "
            f"zenith range: {zn.min():.1f}..{zn.max():.1f} deg"
        )


if __name__ == "__main__":
    main()
