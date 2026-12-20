import warnings
import numpy as np
from scipy.integrate import quad

from trumpy.atmosphere import (
    MIE_PHASE_STEP,
    MIE_PHASE_TABLE,
    AerosolModel,
    Atmosphere,
    HydrostaticProfile,
)
from trumpy.camera import CameraAssembly
from trumpy.cherenkov import (
    DELTA_COEFFICIENT_PA,
    ELECTRON_MASS_EV,
    TWO_PI_ALPHA,
    NerlingCherenkov,
)
from trumpy.electronics import PMTState, TAFADCFrontEnd, generate_ta_impulse_response
from trumpy.fluorescence import KakimotoYield, default_wavelength_bands
from trumpy.shower import GaisserHillasProfile, get_moliere_radius
from trumpy.simulation import Simulation
from trumpy.telescope import FDSite, TelescopeGeometry
from trumpy.track import Track


def _legacy_nerling_integral_quad(s: float, delta: float) -> float:
    """Reference integration of nerling.c:215-220, 336-343 using adaptive scipy.integrate.quad."""
    if not (0.0 < s <= 3.0) or delta <= 0.0:
        return 0.0
    en = ELECTRON_MASS_EV / np.sqrt(2.0 * delta)
    lE0 = np.log10(en)

    def integrand(logE):
        E = 10.0 ** logE
        e_mev = E * 1.0e-6
        a = e_mev * 1.45098e-1 * np.exp(6.20114 * s - 5.96851e-1 * s * s)
        b = e_mev + 6.42522 - 1.53183 * s
        c = e_mev + 168.168 - 42.1368 * s
        f = a * (c ** (-s)) / b
        y = 2.0 * delta - (ELECTRON_MASS_EV * ELECTRON_MASS_EV) / (E * E)
        return y * f

    val, _ = quad(integrand, lE0, lE0 + 4.0, epsrel=1e-11, epsabs=0.0)
    return np.log(10.0) * val


def test_delta_threshold_and_electron_spectrum():
    """Verifies air refractivity delta, Cherenkov threshold, and Nerling f_e(s, E)."""
    cv = NerlingCherenkov()

    # Sea level: P = 101325 Pa (101.325 kPa), T = 288.15 K
    delta = cv.get_delta(101325.0, 288.15)
    expected_delta = 7.86e-4 * (101325.0 * 1e-3) / 288.15
    np.testing.assert_allclose(delta, expected_delta, rtol=1e-14)
    assert abs(delta - 2.7639e-4) < 1e-6

    e_th_mev = cv.threshold_energy_ev(delta) * 1e-6
    np.testing.assert_allclose(e_th_mev, 0.510991918 / np.sqrt(2.0 * expected_delta), rtol=1e-12)
    assert 21.0 < e_th_mev < 22.5  # ~21.7 MeV at sea level

    # Differential electron spectrum matches nerling.c:195-210
    ages = np.array([0.5, 1.0, 1.5])
    energies_ev = np.array([30e6, 100e6, 1000e6])
    fe = cv.differential_electron_spectrum(ages, energies_ev)
    assert fe.shape == (3,)
    assert np.all(fe > 0.0)
    # Harder spectrum at younger shower age (s = 0.5 > s = 1.5 at 1 GeV)
    fe_1gev = cv.differential_electron_spectrum(ages, np.full(3, 1e9))
    assert fe_1gev[0] > fe_1gev[1] > fe_1gev[2]


def test_cherenkov_integral_matches_quad():
    """Verifies vectorized Gauss-Legendre quadrature matches adaptive quad to < 1e-8."""
    cv = NerlingCherenkov()
    profile = HydrostaticProfile()

    alts = np.array([0.0, 5000.0, 12000.0, 25000.0, 10000.0, 10000.0])
    ages = np.array([0.4, 0.8, 1.0, 1.4, 0.0, 3.5])
    deltas = cv.get_delta(profile.get_pressure(alts), profile.get_temperature(alts))

    vec = cv.cherenkov_integral(ages, deltas)
    ref = np.array([_legacy_nerling_integral_quad(s, d) for s, d in zip(ages, deltas)])

    np.testing.assert_allclose(vec, ref, rtol=1e-8, atol=1e-15)
    # Out-of-range ages (s <= 0 or s > 3) return exactly 0
    assert vec[4] == 0.0
    assert vec[5] == 0.0


def test_cv_spectrum_and_photon_increment_rate():
    """Verifies Frank-Tamm cv_spectrum and getCvPhotonIncrRate against nerling.c."""
    cv = NerlingCherenkov()
    wl = default_wavelength_bands()  # 50 bands of 5 nm from 250..500 nm
    spec = cv.cv_spectrum(wl)
    assert spec.shape == (50,)

    # Direct comparison against nerling.c:257-263 loop
    expected_spec = np.empty(50, dtype=np.float64)
    w = 250.0e-9
    for i in range(50):
        w_next = w + 5.0e-9
        expected_spec[i] = (TWO_PI_ALPHA / w - TWO_PI_ALPHA / w_next) / 100.0
        w = w_next
    np.testing.assert_allclose(spec, expected_spec, rtol=1e-12)

    # Single-band broadband default integrates [300, 400] nm
    spec_1 = cv.cv_spectrum(np.array([350.0]))
    in_300_400 = (wl >= 300.0) & (wl < 400.0)
    np.testing.assert_allclose(spec_1[0], np.sum(spec[in_300_400]), rtol=1e-12)

    # Photon increment rate at sea level, s = 1.0
    profile = HydrostaticProfile()
    alt = np.array([0.0, 5000.0, 15000.0])
    age = np.array([1.0, 1.0, 0.7])
    rho = profile.get_density(alt)
    press = profile.get_pressure(alt)
    temp = profile.get_temperature(alt)

    dncv = cv.photon_increment_rate(age, rho, press, temp, wl)
    assert dncv.shape == (3, 50)
    assert np.all(dncv > 0.0)

    # Physical sanity check: dN/dl = dN/dX * (rho_g_cm3 * 100 cm/m) over 300-400 nm
    # At sea level, s = 1, average e+/- in shower produces O(2-10) Cherenkov photons/m in 300-400 nm
    dn_dl_sea = np.sum(dncv[0, in_300_400]) * (rho[0] * 0.1)
    assert 1.0 < dn_dl_sea < 15.0


def test_phase_functions_and_normalization():
    """Verifies direct Cherenkov, Mie, and Rayleigh phase functions and 4*pi normalization."""
    profile = HydrostaticProfile()
    p0 = float(profile.get_pressure(2000.0))
    t0 = float(profile.get_temperature(2000.0))

    # 1. Rayleigh phase function: analytical values + exact integral = 1
    q_grid = np.linspace(1e-5, np.pi - 1e-5, 2000)
    pf_ray = Atmosphere.rayleigh_scatter_function(q_grid)
    np.testing.assert_allclose(
        Atmosphere.rayleigh_scatter_function(np.array([0.0, np.pi / 2.0, np.pi])),
        np.array([3.0 / (8.0 * np.pi), 3.0 / (16.0 * np.pi), 3.0 / (8.0 * np.pi)]),
        rtol=1e-12,
    )
    norm_ray = np.trapezoid(pf_ray * 2.0 * np.pi * np.sin(q_grid), q_grid)
    np.testing.assert_allclose(norm_ray, 1.0, rtol=1e-5)

    # 2. Mie phase function: exact table points, midpoint log-linear interpolation, boundary clamping
    exact_angles = np.arange(len(MIE_PHASE_TABLE)) * MIE_PHASE_STEP
    np.testing.assert_allclose(
        Atmosphere.mie_scatter_function(exact_angles), MIE_PHASE_TABLE, rtol=1e-12
    )
    mid_q = 1.5 * MIE_PHASE_STEP
    expected_mid = np.sqrt(MIE_PHASE_TABLE[1] * MIE_PHASE_TABLE[2])
    np.testing.assert_allclose(
        Atmosphere.mie_scatter_function(mid_q), expected_mid, rtol=1e-12
    )

    # 3. Direct Cherenkov phase function (traditional & full Nerling Eq. 21)
    for trad in (True, False):
        cv = NerlingCherenkov(traditional_phase=trad)
        pf = cv.phase_function(
            np.full_like(q_grid, 1.0),
            np.full_like(q_grid, p0),
            np.full_like(q_grid, t0),
            q_grid,
        )
        assert np.all(np.isfinite(pf))
        assert np.all(pf >= 0.0)
        # Forward-peaked: much brighter at 2 deg than at 45 deg
        assert pf[np.argmin(np.abs(q_grid - np.deg2rad(2.0)))] > 100.0 * pf[np.argmin(np.abs(q_grid - np.deg2rad(45.0)))]
        # Integral over 0..pi * 2*pi*sin(q) dq ~ 1 for traditional (and O(1) for Nerling Eq. 21)
        norm_cv = np.trapezoid(pf * 2.0 * np.pi * np.sin(q_grid), q_grid)
        if trad:
            np.testing.assert_allclose(norm_cv, 1.0, rtol=1e-3)
        else:
            assert 0.85 < norm_cv < 1.15

        # Guarded at q = 0 (no NaN/Inf or RuntimeWarning)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            pf_zero = cv.phase_function(np.array([1.0]), np.array([p0]), np.array([t0]), np.array([0.0]))
        assert np.all(np.isfinite(pf_zero))


def _build_track(atmos: Atmosphere, impact: np.ndarray, uv: np.ndarray, nseg: int = 80) -> Track:
    """Helper to build a realistic Gaisser-Hillas Track along direction uv ending at impact."""
    uv = uv / np.linalg.norm(uv)
    zenith = float(np.arccos(np.clip(-uv[2], -1.0, 1.0)))
    # Trace from 12 km above ground down to impact
    length = 10600.0 / max(-uv[2], 0.1)
    distances = np.linspace(length, 0.0, nseg)
    positions = impact[np.newaxis, :] + distances[:, np.newaxis] * (-uv[np.newaxis, :])
    dlseg = np.full(nseg, length / max(nseg - 1, 1))
    dlmid = 0.5 * dlseg

    altitudes = positions[:, 2]
    slant_depths = atmos.get_slant_depth(altitudes, zenith)
    safe_x = np.clip(slant_depths, 1e-3, None)
    dxseg = np.clip(np.gradient(slant_depths), 0.0, None)

    gh = GaisserHillasProfile(x0=-75.8, xmax=773.2, nmax=6.692e9, lambda_inv=59.9)
    mid_alts = positions[:, 2] + dlmid * uv[2]
    densities = atmos.get_density(mid_alts)

    return Track(
        species=14,
        log_e=19.0,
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


def _build_site(wl: np.ndarray, site_pos: np.ndarray, axis_z: np.ndarray) -> FDSite:
    camera = CameraAssembly.default_ta_camera(n_wavelengths=len(wl))
    n_tubes = len(camera.pmt_vectors)

    axis_z = axis_z / np.linalg.norm(axis_z)
    ref_up = np.array([0.0, 0.0, 1.0])
    axis_x = np.cross(ref_up, axis_z)
    if np.linalg.norm(axis_x) < 1e-6:
        axis_x = np.array([0.0, 1.0, 0.0])
    else:
        axis_x /= np.linalg.norm(axis_x)
    axis_y = np.cross(axis_z, axis_x)
    site2cam = np.vstack([axis_x, axis_y, axis_z])[np.newaxis, :, :]

    geometry = TelescopeGeometry(
        mirror_centers=np.array([[0.0, 0.0, 0.0]]),
        mirror_radii=np.array([6.067]),
        camera_rotations=site2cam,
        pmt_vectors=camera.pmt_vectors[np.newaxis, :, :],
        pmt_live_flags=np.ones((1, n_tubes), dtype=bool),
        mirror_pointing=axis_z[np.newaxis, :],
        mirror_diameters=np.array([3.3]),
        camera_separations=np.array([3.0]),
        spot_size_blur=np.array([0.005]),
        local_vsite=site_pos,
        site2clf=np.eye(3),
    )
    pmt_state = PMTState(
        gain=np.ones(n_tubes),
        pedestal=np.full(n_tubes, 100.0),
        pedestal_rms=np.full(n_tubes, 2.0),
        live_flag=np.ones(n_tubes, dtype=bool),
    )
    electronics = TAFADCFrontEnd(
        sample_rate_mhz=10.0,
        trace_length_bins=256,
        impulse_response=generate_ta_impulse_response(),
        nsb_rate_mhz=9.0,
    )
    return FDSite(
        site_id=0,
        geometry=geometry,
        camera=camera,
        pmt_state=pmt_state,
        electronics=electronics,
        wavelength_bands=wl,
    )


def test_cherenkov_production_and_observed_track_matches_fdsite_c():
    """Verifies track Cherenkov beam recurrence and ObservedTrack n_cv_dir/mie/ray."""
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )
    wl = default_wavelength_bands()

    # 1. Vertical shower at (0, 0, 1400) observed from (10000, 0, 1400) -> large viewing angles (~60-90 deg)
    track_vert = _build_track(atmos, np.array([0.0, 0.0, 1400.0]), np.array([0.0, 0.0, -1.0]))
    pcv, ncv = atmos.get_cherenkov_production(
        track_vert.positions,
        track_vert.track_uv,
        track_vert.dlseg,
        track_vert.dlmid,
        track_vert.dxseg,
        track_vert.age,
        track_vert.nch,
        wl,
    )
    assert pcv.shape == (track_vert.nseg, 50)
    assert ncv.shape == (track_vert.nseg, 50)
    np.testing.assert_array_equal(pcv[0], 0.0)
    np.testing.assert_array_equal(ncv[0], 0.0)
    assert np.all(pcv >= 0.0)
    assert np.all(ncv >= 0.0)
    # Beam grows through shower maximum
    assert np.sum(ncv[-1]) > np.sum(ncv[10])

    track_vert.nfl = atmos.get_fluorescence_yield(track_vert.altitude, track_vert.dedep, wl)
    track_vert.pcv = pcv
    track_vert.ncv = ncv

    site = _build_site(wl, np.array([10000.0, 0.0, 1400.0]), np.array([-1.0, 0.0, 0.32]))
    trans_vert = atmos.get_transmission(track_vert.midpoints, site.mirror_centers, wl)
    obs_vert = site.get_observed_track(
        track_vert,
        attenuated_fluorescence=track_vert.nfl[:, np.newaxis, :] * trans_vert,
        transmission=trans_vert,
        atmosphere=atmos,
    )

    assert obs_vert.n_cv_dir.shape == (1, track_vert.nseg, 50)
    assert obs_vert.n_cv_mie.shape == (1, track_vert.nseg, 50)
    assert obs_vert.n_cv_ray.shape == (1, track_vert.nseg, 50)
    # Last segment is zero per fdsite.c:269-271
    np.testing.assert_array_equal(obs_vert.n_cv_dir[:, -1, :], 0.0)
    np.testing.assert_array_equal(obs_vert.n_cv_mie[:, -1, :], 0.0)
    np.testing.assert_array_equal(obs_vert.n_cv_ray[:, -1, :], 0.0)

    # Direct verification against scalar fdsite.c:252-292 on an in-FOV segment
    in_fov_idx = np.flatnonzero(obs_vert.in_fov[0, :-1])
    assert len(in_fov_idx) > 0
    i = int(in_fov_idx[len(in_fov_idx) // 2])
    fmie, fray = atmos.get_cherenkov_scatter_fractions(
        track_vert.positions, track_vert.track_uv, track_vert.dlseg, track_vert.dxseg, wl
    )
    pf_cer, pf_mie, pf_ray = atmos.get_cherenkov_phase_functions(
        track_vert.midpoints[:, 2], track_vert.age, obs_vert.q_view
    )
    geo = obs_vert.geo_factor[0, i]
    att = trans_vert[i, 0, :]
    beam_i = 0.5 * (ncv[i + 1] + ncv[i])

    np.testing.assert_allclose(
        obs_vert.n_cv_dir[0, i],
        pcv[i + 1] * att * (4.0 * np.pi * geo * pf_cer[i]),
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        obs_vert.n_cv_mie[0, i],
        beam_i * fmie[i] * (1.0 - fray[i]) * att * (4.0 * np.pi * geo * pf_mie[i]),
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        obs_vert.n_cv_ray[0, i],
        beam_i * fray[i] * (1.0 - fmie[i]) * att * (4.0 * np.pi * geo * pf_ray[i]),
        rtol=1e-12,
    )

    # At large viewing angle (vertical shower 10 km away), scattered Cherenkov >> direct Cherenkov
    tot_dir_vert = float(np.sum(obs_vert.n_cv_dir))
    tot_mie_vert = float(np.sum(obs_vert.n_cv_mie))
    tot_ray_vert = float(np.sum(obs_vert.n_cv_ray))
    assert tot_ray_vert > 0.0 and tot_mie_vert > 0.0
    assert (tot_ray_vert + tot_mie_vert) > 10.0 * tot_dir_vert

    # 2. Tilted shower heading toward the detector (small viewing angle ~ 5-10 deg):
    # Direct Cherenkov should become very strong and exceed vertical-shower direct Cherenkov by orders of magnitude
    uv_toward = np.array([1.0, 0.0, -1.0]) / np.sqrt(2.0)
    impact_near = np.array([9000.0, 0.0, 1400.0])  # lands 1 km in front of site at (10000, 0, 1400)
    track_near = _build_track(atmos, impact_near, uv_toward)
    track_near.nfl = atmos.get_fluorescence_yield(track_near.altitude, track_near.dedep, wl)
    track_near.pcv, track_near.ncv = atmos.get_cherenkov_production(
        track_near.positions,
        track_near.track_uv,
        track_near.dlseg,
        track_near.dlmid,
        track_near.dxseg,
        track_near.age,
        track_near.nch,
        wl,
    )
    site_near = _build_site(wl, np.array([10000.0, 0.0, 1400.0]), np.array([-1.0, 0.0, 1.0]))
    trans_near = atmos.get_transmission(track_near.midpoints, site_near.mirror_centers, wl)
    obs_near = site_near.get_observed_track(
        track_near,
        attenuated_fluorescence=track_near.nfl[:, np.newaxis, :] * trans_near,
        transmission=trans_near,
        atmosphere=atmos,
    )
    tot_dir_near = float(np.sum(obs_near.n_cv_dir))
    tot_fl_near = float(np.sum(obs_near.n_fl))
    assert tot_dir_near > 1e4 * tot_dir_vert
    assert tot_dir_near > tot_fl_near


def test_simulation_end_to_end_with_cherenkov():
    """Verifies Simulation.run() populates Cherenkov arrays and executes cleanly on 50 bands."""
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )
    wl = default_wavelength_bands()
    site = _build_site(wl, np.array([10000.0, 0.0, 1400.0]), np.array([-1.0, 0.0, 0.32]))
    track = _build_track(atmos, np.array([0.0, 0.0, 1400.0]), np.array([0.0, 0.0, -1.0]))

    class SingleTrackSource:
        def generate_event(self, rng, timestamp):
            return track

    class OneTrialSchedule:
        def get_trials(self):
            yield 0, 1000.0

    sim = Simulation(
        experiment=site,
        atmosphere=atmos,
        source=SingleTrackSource(),
        schedule=OneTrialSchedule(),
        seed=42,
    )
    results = sim.run()
    assert len(results) == 1
    assert track.pcv.shape == (track.nseg, 50)
    assert track.ncv.shape == (track.nseg, 50)
    assert float(np.sum(track.ncv)) > 0.0


if __name__ == "__main__":
    test_delta_threshold_and_electron_spectrum()
    test_cherenkov_integral_matches_quad()
    test_cv_spectrum_and_photon_increment_rate()
    test_phase_functions_and_normalization()
    test_cherenkov_production_and_observed_track_matches_fdsite_c()
    test_simulation_end_to_end_with_cherenkov()
    print("All Cherenkov tests passed!")
