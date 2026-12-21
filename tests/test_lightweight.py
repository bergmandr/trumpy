import numpy as np

from trumpy.atmosphere import AerosolModel, Atmosphere, HydrostaticProfile
from trumpy.camera import (
    DEFAULT_BG3_TRANS_50,
    DEFAULT_MIRROR_REFLECTIVITY_50,
    DEFAULT_PARAGLAS_TRANS_50,
    DEFAULT_PMT_MAX_QE,
    DEFAULT_PMT_REL_QE_50,
    OpticalThroughput,
)
from trumpy.fluorescence import KakimotoYield, default_wavelength_bands
from trumpy.lightweight import (
    LightweightSite,
    LightweightSiteGeometry,
    PEThresholdTrigger,
    SNRContiguousTrigger,
    longest_contiguous_run,
    nsb_rate_from_sky_brightness,
)
from trumpy.shower import GaisserHillasProfile, get_moliere_radius
from trumpy.simulation import Simulation
from trumpy.track import Track


def _make_vertical_track(
    atmos: Atmosphere,
    impact: np.ndarray,
    log_e: float = 19.0,
    nmax: float = 6.692e9,
    nseg: int = 100,
) -> Track:
    uv = np.array([0.0, 0.0, -1.0])
    zenith = 0.0
    length = 10600.0
    distances = np.linspace(length, 0.0, nseg)
    positions = impact[np.newaxis, :] + distances[:, np.newaxis] * (-uv[np.newaxis, :])
    dlseg = np.full(nseg, length / max(nseg - 1, 1))
    dlmid = 0.5 * dlseg

    altitudes = positions[:, 2]
    slant_depths = atmos.get_slant_depth(altitudes, zenith)
    safe_x = np.clip(slant_depths, 1e-3, None)
    dxseg = np.clip(np.gradient(slant_depths), 0.0, None)

    gh = GaisserHillasProfile(x0=-75.8, xmax=773.2, nmax=nmax, lambda_inv=59.9)
    mid_alts = positions[:, 2] + dlmid * uv[2]
    densities = atmos.get_density(mid_alts)

    return Track(
        species=14,
        log_e=log_e,
        zenith=zenith,
        impact_v=impact,
        track_uv=uv,
        nseg=nseg,
        positions=positions,
        time_gen=np.linspace(0.0, length / 0.299792458, nseg),
        dlseg=dlseg,
        dedep=gh.evaluate_dedep(slant_depths) * dxseg,
        age=3.0 / (1.0 + 2.0 * gh.xmax / safe_x),
        dlmid=dlmid,
        dxseg=dxseg,
        nch=gh.evaluate_particles(slant_depths),
        molrad=get_moliere_radius(densities),
        nfl=np.zeros((nseg, 1)),
        pcv=np.zeros((nseg, 1)),
        ncv=np.zeros((nseg, 1)),
    )


def test_optical_throughput_ta_defaults_and_flat():
    """Verifies 50-band TA default throughput tables, interpolation, and shadow factor."""
    wl_50 = default_wavelength_bands()
    tp = OpticalThroughput.default_ta(wl_50, camera_shadow_fraction=0.135)
    eff = tp.net_efficiency(n_mirrors=3)
    assert eff.shape == (3, 50)

    expected_single = (
        (1.0 - 0.135)
        * DEFAULT_MIRROR_REFLECTIVITY_50
        * DEFAULT_PARAGLAS_TRANS_50
        * DEFAULT_BG3_TRANS_50
        * (DEFAULT_PMT_MAX_QE * DEFAULT_PMT_REL_QE_50)
    )
    for m in range(3):
        np.testing.assert_allclose(eff[m], expected_single, rtol=1e-12)

    # Peak throughput around 350-370 nm should be ~15-18%
    assert 0.14 < float(np.max(eff)) < 0.20
    # Zero outside UV/blue filter passband (<= 257.5 nm and >= 482.5 nm)
    assert eff[0, 0] == 0.0
    assert eff[0, -1] == 0.0

    # Custom / single wavelength interpolation (350 nm)
    tp_1 = OpticalThroughput.default_ta(np.array([350.0]), camera_shadow_fraction=0.0)
    assert tp_1.net_efficiency(1).shape == (1, 1)
    assert 0.15 < float(tp_1.net_efficiency(1)[0, 0]) < 0.25

    # Flat efficiency helper
    tp_flat = OpticalThroughput.flat(n_wavelengths=50, efficiency=0.25, camera_shadow_fraction=0.2)
    np.testing.assert_allclose(tp_flat.net_efficiency(2), 0.20, rtol=1e-12)


def test_single_aperture_fov_and_photon_conservation():
    """Verifies rectangular FOV limits, photon conservation across pixel sizes, and timing."""
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )
    wl = default_wavelength_bands()
    # Vertical shower at (0, 0, 1400); site at (10000, 0, 1400) -> shower is due West (az = 180 deg)
    track = _make_vertical_track(atmos, np.array([0.0, 0.0, 1400.0]))
    track.nfl = atmos.get_fluorescence_yield(track.altitude, track.dedep, wl)
    track.pcv, track.ncv = atmos.get_cherenkov_production(
        track.positions, track.track_uv, track.dlseg, track.dlmid, track.dxseg, track.age, track.nch, wl
    )

    # Single wide rectangular aperture covering az in [120, 240] deg, el in [5, 35] deg
    geom = LightweightSiteGeometry.from_single_aperture(
        site_position=(10000.0, 0.0, 1400.0),
        az_range_deg=(120.0, 240.0),
        el_range_deg=(5.0, 35.0),
        mirror_diameter_m=3.3,
    )
    assert geom.use_cos_theta is False

    # Test strict photon conservation for multiple pixel sizes and random phase
    rng = np.random.default_rng(7)
    for pix_deg, rand_phase in [(0.5, False), (1.0, False), (2.0, False), (1.0, True)]:
        site = LightweightSite(
            site_id=0,
            geometry=geom,
            wavelength_bands=wl,
            pixel_size_deg=pix_deg,
            randomize_pixel_phase=rand_phase,
        )
        trans = atmos.get_transmission(track.midpoints, site.mirror_centers, wl)
        obs = site.get_observed_track(
            track,
            attenuated_fluorescence=track.nfl[:, np.newaxis, :] * trans,
            transmission=trans,
            atmosphere=atmos,
        )
        resp = site.project_to_pixels(track, obs, rng=rng)
        assert len(resp.mirrors) == 1
        mp = resp.mirrors[0]

        # Elevation span is ~30 deg -> n_pixels roughly 30 / pix_deg
        expected_n_approx = 30.0 / pix_deg
        assert expected_n_approx - 3 <= mp.n_pixels <= expected_n_approx + 4

        # Check all in-FOV pixel elevations lie near [5, 35] deg and az offset near 0 deg
        el_deg = np.rad2deg(mp.theta_y)
        az_off_deg = np.rad2deg(mp.theta_x)
        np.testing.assert_allclose(az_off_deg, 0.0, atol=1e-6)
        assert el_deg.min() >= 4.0 - pix_deg
        assert el_deg.max() <= 36.0 + pix_deg

        # Exact photon conservation per light component!
        eff = site.reduct_factor[0, np.newaxis, :]
        expected_fl = float(np.sum(obs.n_fl[0] * eff))
        expected_dir = float(np.sum(obs.n_cv_dir[0] * eff))
        expected_mie = float(np.sum(obs.n_cv_mie[0] * eff))
        expected_ray = float(np.sum(obs.n_cv_ray[0] * eff))

        np.testing.assert_allclose(np.sum(mp.pe_fl), expected_fl, rtol=1e-12)
        np.testing.assert_allclose(np.sum(mp.pe_cv_dir), expected_dir, rtol=1e-12)
        np.testing.assert_allclose(np.sum(mp.pe_cv_mie), expected_mie, rtol=1e-12)
        np.testing.assert_allclose(np.sum(mp.pe_cv_ray), expected_ray, rtol=1e-12)
        np.testing.assert_allclose(
            mp.pe_total, mp.pe_fl + mp.pe_cv_dir + mp.pe_cv_mie + mp.pe_cv_ray, rtol=1e-12
        )

        # Monotonic arrival times and positive dwell times
        assert np.all(mp.dt_ns > 0.0)
        assert np.all(np.diff(mp.t_start_ns) > 0.0)
        assert np.all(np.diff(mp.t_mean_ns) > 0.0)

    # Aperture pointing East (az in [-60, 60] deg) should see ZERO pixels of a West shower
    geom_east = LightweightSiteGeometry.from_single_aperture(
        site_position=(10000.0, 0.0, 1400.0),
        az_range_deg=(-60.0, 60.0),
        el_range_deg=(5.0, 35.0),
    )
    site_east = LightweightSite(site_id=0, geometry=geom_east, wavelength_bands=wl)
    trans_e = atmos.get_transmission(track.midpoints, site_east.mirror_centers, wl)
    obs_e = site_east.get_observed_track(track, track.nfl[:, None, :] * trans_e, trans_e, atmos)
    resp_e = site_east.project_to_pixels(track, obs_e)
    assert len(resp_e.mirrors) == 0


def test_overlapping_mirror_ring_doubles_not_splits():
    """Verifies two overlapping square-ish mirrors each receive the full light independently."""
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )
    wl = default_wavelength_bands()
    track = _make_vertical_track(atmos, np.array([0.0, 0.0, 1400.0]))
    track.nfl = atmos.get_fluorescence_yield(track.altitude, track.dedep, wl)
    track.pcv, track.ncv = atmos.get_cherenkov_production(
        track.positions, track.track_uv, track.dlseg, track.dlmid, track.dxseg, track.age, track.nch, wl
    )

    # Two identical overlapping mirrors both centered on az=180, el=18 (full overlap!)
    # plus a third mirror pointing away at az=0
    geom_ring = LightweightSiteGeometry.from_mirror_ring(
        site_position=(10000.0, 0.0, 1400.0),
        azimuths_deg=[180.0, 180.0, 0.0],
        elevations_deg=[18.0, 18.0, 18.0],
        fov_x_deg=18.0,
        fov_y_deg=16.0,
        mirror_diameter_m=3.3,
    )
    geom_single = LightweightSiteGeometry.from_mirror_ring(
        site_position=(10000.0, 0.0, 1400.0),
        azimuths_deg=[180.0],
        elevations_deg=[18.0],
        fov_x_deg=18.0,
        fov_y_deg=16.0,
        mirror_diameter_m=3.3,
    )

    site_ring = LightweightSite(site_id=0, geometry=geom_ring, wavelength_bands=wl, pixel_size_deg=1.0)
    site_single = LightweightSite(site_id=0, geometry=geom_single, wavelength_bands=wl, pixel_size_deg=1.0)

    t_ring = atmos.get_transmission(track.midpoints, site_ring.mirror_centers, wl)
    obs_ring = site_ring.get_observed_track(track, track.nfl[:, None, :] * t_ring, t_ring, atmos)
    resp_ring = site_ring.project_to_pixels(track, obs_ring)

    t_single = atmos.get_transmission(track.midpoints, site_single.mirror_centers, wl)
    obs_single = site_single.get_observed_track(track, track.nfl[:, None, :] * t_single, t_single, atmos)
    resp_single = site_single.project_to_pixels(track, obs_single)

    # Mirrors 0 and 1 both see the track; mirror 2 (az=0) does not
    assert [mp.mirror_id for mp in resp_ring.mirrors] == [0, 1]
    assert len(resp_single.mirrors) == 1

    # Each overlapping mirror sees the EXACT same full PE profile as the single mirror (doubling, not splitting!)
    ref_pe = resp_single.mirrors[0].pe_total
    np.testing.assert_allclose(resp_ring.mirrors[0].pe_total, ref_pe, rtol=1e-12)
    np.testing.assert_allclose(resp_ring.mirrors[1].pe_total, ref_pe, rtol=1e-12)

    # Also test partial overlap: two mirrors at az=175 deg and az=185 deg with 18 deg FOV each
    # (180 deg lies inside both [-9, +9] boxes!)
    geom_partial = LightweightSiteGeometry.from_mirror_ring(
        site_position=(10000.0, 0.0, 1400.0),
        azimuths_deg=[175.0, 185.0],
        elevations_deg=[18.0, 18.0],
        fov_x_deg=18.0,
        fov_y_deg=16.0,
        mirror_diameter_m=3.3,
    )
    site_partial = LightweightSite(site_id=0, geometry=geom_partial, wavelength_bands=wl, pixel_size_deg=1.0)
    t_p = atmos.get_transmission(track.midpoints, site_partial.mirror_centers, wl)
    obs_p = site_partial.get_observed_track(track, track.nfl[:, None, :] * t_p, t_p, atmos)
    resp_p = site_partial.project_to_pixels(track, obs_p)
    assert [mp.mirror_id for mp in resp_p.mirrors] == [0, 1]
    # Symmetric +/- 5 deg azimuth offsets give identical PE profiles on both mirrors
    np.testing.assert_allclose(resp_p.mirrors[0].pe_total, resp_p.mirrors[1].pe_total, rtol=1e-12)
    # Off-axis cos(5 deg) foreshortening reduces flux slightly compared to on-axis mirror
    assert float(np.sum(resp_p.mirrors[0].pe_total)) < float(np.sum(ref_pe))


def test_triggers_and_helpers():
    """Verifies longest_contiguous_run, nsb helper, SNRContiguousTrigger, and PEThresholdTrigger."""
    assert longest_contiguous_run(np.array([], dtype=bool)) == 0
    assert longest_contiguous_run(np.array([False, False])) == 0
    assert longest_contiguous_run(np.array([True, False, True, True, True, False, True])) == 3

    # Sky brightness helper check: 1 ph/(m^2 sr ns) * 10 m^2 * (1 deg)^2 * 0.2 * 1000 MHz/(PE/ns)
    rate_mhz = nsb_rate_from_sky_brightness(1.0, 10.0, np.deg2rad(1.0), avg_efficiency=0.2)
    np.testing.assert_allclose(rate_mhz, 10.0 * (np.deg2rad(1.0) ** 2) * 0.2 * 1000.0, rtol=1e-12)

    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )
    wl = default_wavelength_bands()
    geom = LightweightSiteGeometry.from_mirror_ring(
        site_position=(10000.0, 0.0, 1400.0),
        azimuths_deg=[180.0],
        elevations_deg=[18.0],
        fov_x_deg=18.0,
        fov_y_deg=16.0,
    )

    # Bright 10^19 eV shower vs faint 10^16 eV-equivalent shower (1000x smaller nmax)
    track_bright = _make_vertical_track(atmos, np.array([0.0, 0.0, 1400.0]), log_e=19.0, nmax=6.692e9)
    track_faint = _make_vertical_track(atmos, np.array([0.0, 0.0, 1400.0]), log_e=19.0, nmax=6.692e6)

    for trk in (track_bright, track_faint):
        trk.nfl = atmos.get_fluorescence_yield(trk.altitude, trk.dedep, wl)
        trk.pcv, trk.ncv = atmos.get_cherenkov_production(
            trk.positions, trk.track_uv, trk.dlseg, trk.dlmid, trk.dxseg, trk.age, trk.nch, wl
        )

    rng = np.random.default_rng(123)

    # Deterministic SNRContiguousTrigger
    snr_trig = SNRContiguousTrigger(snr_threshold=5.0, min_pixels=5, nsb_rate_mhz=9.0, apply_poisson=False)
    site_snr = LightweightSite(0, geom, wl, pixel_size_deg=1.0, trigger=snr_trig)

    t_b = atmos.get_transmission(track_bright.midpoints, site_snr.mirror_centers, wl)
    resp_b = site_snr.trace_photons(track_bright, track_bright.nfl[:, None, :] * t_b, rng, t_b, atmos)
    ro_b, trig_b = site_snr.evaluate_trigger(resp_b, rng)
    assert trig_b is True
    assert int(ro_b[0].longest_run) >= 5

    t_f = atmos.get_transmission(track_faint.midpoints, site_snr.mirror_centers, wl)
    resp_f = site_snr.trace_photons(track_faint, track_faint.nfl[:, None, :] * t_f, rng, t_f, atmos)
    ro_f, trig_f = site_snr.evaluate_trigger(resp_f, rng)
    assert trig_f is False
    assert int(ro_f[0].longest_run) < 5

    # PEThresholdTrigger
    pe_trig = PEThresholdTrigger(min_pe_per_pixel=25.0, min_pixels=5, min_total_pe=500.0, apply_poisson=False)
    site_pe = LightweightSite(0, geom, wl, pixel_size_deg=1.0, trigger=pe_trig)
    ro_pe_b, trig_pe_b = site_pe.evaluate_trigger(resp_b, rng)
    ro_pe_f, trig_pe_f = site_pe.evaluate_trigger(resp_f, rng)
    assert trig_pe_b is True
    assert trig_pe_f is False


def test_simulation_end_to_end_lightweight():
    """Verifies LightweightSite runs seamlessly inside Simulation.run() on 50 wavelength bands."""
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )
    wl = default_wavelength_bands()
    geom = LightweightSiteGeometry.from_mirror_ring(
        site_position=(10000.0, 0.0, 1400.0),
        azimuths_deg=[175.0, 185.0],
        elevations_deg=[18.0, 18.0],
        fov_x_deg=18.0,
        fov_y_deg=16.0,
    )
    site = LightweightSite(
        site_id=0,
        geometry=geom,
        wavelength_bands=wl,
        pixel_size_deg=1.0,
        trigger=SNRContiguousTrigger(snr_threshold=5.0, min_pixels=5, apply_poisson=True),
    )

    class TwoTrackSource:
        def generate_event(self, rng, timestamp):
            return _make_vertical_track(atmos, np.array([0.0, 0.0, 1400.0]))

    class TwoTrialSchedule:
        def get_trials(self):
            yield 0, 1000.0
            yield 1, 2000.0

    sim = Simulation(
        experiment=site,
        atmosphere=atmos,
        source=TwoTrackSource(),
        schedule=TwoTrialSchedule(),
        seed=42,
    )
    results = sim.run()
    assert len(results) == 2
    assert len(results[0].readout) == 2  # Both overlapping mirrors recorded
    assert bool(results[0].readout[0].mirror_triggered) is True
    assert bool(results[0].readout[1].mirror_triggered) is True
    assert float(np.sum(results[0].readout[0].pe_fl)) > 0.0
    assert float(np.sum(results[0].readout[0].pe_cv_ray)) > 0.0


if __name__ == "__main__":
    test_optical_throughput_ta_defaults_and_flat()
    test_single_aperture_fov_and_photon_conservation()
    test_overlapping_mirror_ring_doubles_not_splits()
    test_triggers_and_helpers()
    test_simulation_end_to_end_lightweight()
    print("All lightweight mirror optics tests passed!")
