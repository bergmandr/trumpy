import numpy as np
from scipy.integrate import quad

from trumpy.atmosphere import AerosolModel, Atmosphere, HydrostaticProfile
from trumpy.fluorescence import KakimotoYield, default_wavelength_bands
from trumpy.generator import (
    AirShowerGenerator,
    AugerLRProfileSampler,
    CircleImpactRegion,
    FlatEarthGeometry,
    PolygonImpactRegion,
)
from trumpy.lightweight import (
    LightweightSite,
    LightweightSiteGeometry,
    SNRContiguousTrigger,
)
from trumpy.shower import GaisserHillasProfile, nerling_alpha_eff, shower_age
from trumpy.simulation import Simulation


def test_nerling_alpha_eff_and_auger_lr_normalization():
    """Verifies nerling_alpha_eff (DEDX_MODEL=1) and exact Auger (L, R) energy normalization."""
    # Check nerling_alpha_eff against direct formula from legacy nerling.c:69-73, 177
    ages = np.array([0.1, 0.5, 1.0, 1.5, 2.0])
    c1, c2, c3, c4, c5 = 3.90883, 1.05301, 9.91717, 2.41715, 0.13180
    expected = c1 / np.power(c2 + ages, c3) + c4 + c5 * ages
    np.testing.assert_allclose(nerling_alpha_eff(ages, dedx_model=1), expected, rtol=1e-12)

    # Check Auger (L, R) round-trip and exact energy normalization across diverse (Xmax, L, R)
    # including both X0 < 0 and X0 > 0 cases
    cases = [
        (773.2, 225.5, 0.2656, 1e19, 0.0),
        (550.0, 200.0, 0.35,   1e18, 0.0),
        (950.0, 250.0, 0.18,   3e19, 0.10),  # X0 < 0 (-438.9)
        (900.0, 180.0, 0.45,   1e19, 0.0),   # X0 > 0 (+500.0)
    ]
    for xmax, L, R, energy_ev, f_inv in cases:
        gh = GaisserHillasProfile.from_auger_lr(
            xmax=xmax,
            L=L,
            R=R,
            energy_ev=energy_ev,
            dedx_model=1,
            invisible_energy_fraction=f_inv,
        )
        np.testing.assert_allclose(gh.L, L, rtol=1e-12)
        np.testing.assert_allclose(gh.R, R, rtol=1e-12)
        np.testing.assert_allclose(gh.evaluate_particles(np.array([xmax]))[0], gh.nmax, rtol=1e-12)

        # Independent adaptive quad check of total deposited energy over physical atmosphere X >= 0
        x_lo = max(0.0, gh.x0)
        e_quad_mev, _ = quad(
            lambda x: float(gh.evaluate_dedep_nerling(np.array([x]), dedx_model=1)[0]),
            x_lo,
            xmax + 30.0 * L,
            points=[xmax],
            epsrel=1e-8,
        )
        expected_e_cal_mev = (1.0 - f_inv) * energy_ev * 1e-6
        np.testing.assert_allclose(e_quad_mev, expected_e_cal_mev, rtol=1e-5)


def test_inverse_grammage_lookup():
    """Verifies Atmosphere.get_altitude_from_grammage round-trips cleanly across 0..50 km."""
    profile = HydrostaticProfile()
    alts = np.linspace(0.0, 50000.0, 51)
    grammages = profile.get_grammage(alts)
    recovered = profile.get_altitude_from_grammage(grammages)
    # Within 1 meter over the entire 0..50 km range
    np.testing.assert_allclose(recovered, alts, atol=1.0)


def test_impact_regions_circle_and_polygon():
    """Verifies CircleImpactRegion and convex/concave PolygonImpactRegion areas and sampling."""
    rng = np.random.default_rng(101)

    # 1. Circle
    circle = CircleImpactRegion(center_xy=(1000.0, -2000.0), radius_m=5000.0)
    np.testing.assert_allclose(circle.area_m2, np.pi * 5000.0 ** 2, rtol=1e-12)
    pts_c = circle.sample(rng, size=5000)
    assert pts_c.shape == (5000, 2)
    assert np.all(circle.contains(pts_c[:, 0], pts_c[:, 1]))
    # Mean radius on uniform disk is (2/3) * R
    radii = np.hypot(pts_c[:, 0] - 1000.0, pts_c[:, 1] + 2000.0)
    np.testing.assert_allclose(np.mean(radii), (2.0 / 3.0) * 5000.0, rtol=0.03)

    # 2. Convex square polygon (10 km x 10 km)
    sq = PolygonImpactRegion([(-5000, -5000), (5000, -5000), (5000, 5000), (-5000, 5000)])
    np.testing.assert_allclose(sq.area_m2, 1.0e8, rtol=1e-12)
    pts_sq = sq.sample(rng, size=2000)
    assert np.all(sq.contains(pts_sq[:, 0], pts_sq[:, 1]))

    # 3. Non-convex L-shaped polygon: 10x10 minus top-right 5x5 cutout -> area = 75 km^2
    l_shape = PolygonImpactRegion([
        (0.0, 0.0), (10000.0, 0.0), (10000.0, 5000.0),
        (5000.0, 5000.0), (5000.0, 10000.0), (0.0, 10000.0),
    ])
    np.testing.assert_allclose(l_shape.area_m2, 7.5e7, rtol=1e-12)
    pts_l = l_shape.sample(rng, size=3000)
    assert np.all(l_shape.contains(pts_l[:, 0], pts_l[:, 1]))
    # None should fall inside the excluded top-right quadrant (x > 5000 and y > 5000)
    assert not np.any((pts_l[:, 0] > 5000.0) & (pts_l[:, 1] > 5000.0))


def test_direction_and_energy_distributions():
    """Verifies sin(theta)*cos(theta) zenith distribution, thrown aperture, and energy sampling."""
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )
    region = CircleImpactRegion(center_xy=(0.0, 0.0), radius_m=10000.0)
    gen = AirShowerGenerator(
        atmosphere=atmos,
        impact_region=region,
        log_e=19.0,
        zenith_range_deg=(0.0, 60.0),
        azimuth_range_deg=(0.0, 360.0),
    )

    # Thrown projected solid angle = pi * sin^2(60 deg) = 0.75 * pi sr
    np.testing.assert_allclose(gen.thrown_solid_angle_sr, 0.75 * np.pi, rtol=1e-12)
    np.testing.assert_allclose(
        gen.thrown_aperture_m2_sr, region.area_m2 * 0.75 * np.pi, rtol=1e-12
    )

    rng = np.random.default_rng(42)
    cos2_vals = np.array([np.cos(gen._sample_direction(rng)[0]) ** 2 for _ in range(10000)])
    # For p(theta) ~ sin*cos on [0, 60 deg], cos^2(theta) is uniform on [cos^2(60)=0.25, 1.0]
    assert np.all((cos2_vals >= 0.25 - 1e-12) & (cos2_vals <= 1.0 + 1e-12))
    np.testing.assert_allclose(np.mean(cos2_vals), 0.625, atol=0.01)
    np.testing.assert_allclose(np.var(cos2_vals), (0.75 ** 2) / 12.0, rtol=0.05)

    # Power-law energy sampling (E^-3 on logE in [18, 20]): E[E] = 2 * E_min * (1 - 10^-2) / (1 - 10^-4)
    gen_pl = AirShowerGenerator(
        atmosphere=atmos,
        impact_region=region,
        log_e=(18.0, 20.0),
        spectral_index=3.0,
    )
    log_es = np.array([gen_pl._sample_log_e(rng) for _ in range(10000)])
    assert np.all((log_es >= 18.0) & (log_es <= 20.0))
    # Median of E^-3 on [1e18, 1e20]: (E_med/1e18)^-2 = (1 + 10^-4)/2 => log10(E_med) ~ 18.1505
    np.testing.assert_allclose(np.median(log_es), 18.0 + 0.5 * np.log10(2.0), atol=0.02)


def test_generate_event_physics_and_simulation_integration():
    """Verifies generated Track geometry/energy and end-to-end Simulation with LightweightSite."""
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )
    # Polygon in front of a site at (10000, 0, 1400) looking West toward x=0
    region = PolygonImpactRegion([
        (-5000.0, -5000.0),
        (5000.0, -5000.0),
        (5000.0, 5000.0),
        (-5000.0, 5000.0),
    ])
    sampler = AugerLRProfileSampler(
        xmax_range=(550.0, 950.0),
        l_mean=225.0,
        l_std=12.0,
        r_mean=0.27,
        r_std=0.04,
        dedx_model=1,
        invisible_energy_fraction=0.0,
    )
    gen = AirShowerGenerator(
        atmosphere=atmos,
        impact_region=region,
        log_e=19.0,
        zenith_range_deg=(0.0, 60.0),
        profile_sampler=sampler,
        earth=FlatEarthGeometry(ground_altitude_m=1400.0, top_of_atmosphere_m=50000.0),
        dx_step=5.0,
    )

    rng = np.random.default_rng(7)
    # Inspect a tilted shallow-Xmax track (mostly contained above ground)
    gen_contained = AirShowerGenerator(
        atmosphere=atmos,
        impact_region=CircleImpactRegion((0.0, 0.0), 100.0),
        log_e=19.0,
        zenith_range_deg=(55.0, 55.0),
        profile_sampler=AugerLRProfileSampler(xmax_range=(600.0, 600.0), l_std=0.0, r_std=0.0),
        dx_step=5.0,
    )
    trk = gen_contained.generate_event(rng, timestamp=0.0)
    assert trk.xmax == 600.0
    assert trk.profile is not None
    assert np.all(trk.dlseg > 0.0)
    assert np.all((trk.dlmid >= 0.0) & (trk.dlmid <= trk.dlseg))
    assert np.all(np.diff(trk.time_gen) > 0.0)
    # Bottom of last segment lands right on impact_v and reaches t = 0
    bottom = trk.positions[-1] + trk.dlseg[-1] * trk.track_uv
    np.testing.assert_allclose(bottom, trk.impact_v, atol=1e-6)
    t_impact = trk.time_gen[-1] + trk.dlseg[-1] / 0.299792458
    np.testing.assert_allclose(t_impact, 0.0, atol=1e-6)
    # At zenith=55 deg, ground slant depth is ~1550 g/cm^2 >> xmax=600 -> >99% of 10^13 MeV deposited!
    total_dedep_mev = float(np.sum(trk.dedep))
    assert 0.99e13 < total_dedep_mev < 1.005e13

    # End-to-end Simulation.run() with LightweightSite (30 MC trials)
    wl = default_wavelength_bands()
    geom = LightweightSiteGeometry.from_single_aperture(
        site_position=(10000.0, 0.0, 1400.0),
        az_range_deg=(120.0, 240.0),
        el_range_deg=(3.0, 45.0),
        mirror_diameter_m=3.3,
    )
    site = LightweightSite(
        site_id=0,
        geometry=geom,
        wavelength_bands=wl,
        pixel_size_deg=1.0,
        trigger=SNRContiguousTrigger(snr_threshold=5.0, min_pixels=5, apply_poisson=True),
    )

    class FixedTrials:
        def get_trials(self):
            for i in range(30):
                yield i, float(i * 1000.0)

    sim = Simulation(
        experiment=site,
        atmosphere=atmos,
        source=gen,
        schedule=FixedTrials(),
        seed=2026,
    )
    results = sim.run()
    assert len(results) > 0
    assert "xmax" in results.fields
    assert "zenith" in results.fields
    assert "impact_v" in results.fields
    assert "track_uv" in results.fields
    xmax_trig = np.asarray(results.xmax)
    assert np.all((xmax_trig >= 550.0) & (xmax_trig <= 950.0))


if __name__ == "__main__":
    test_nerling_alpha_eff_and_auger_lr_normalization()
    test_inverse_grammage_lookup()
    test_impact_regions_circle_and_polygon()
    test_direction_and_energy_distributions()
    test_generate_event_physics_and_simulation_integration()
    print("All AirShowerGenerator tests passed!")
