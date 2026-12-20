import warnings
import numpy as np

from trumpy.atmosphere import (
    OZONE_COLUMN_DEPTH_DU,
    AerosolModel,
    Atmosphere,
    HydrostaticProfile,
)
from trumpy.fluorescence import KakimotoYield, default_wavelength_bands


def _legacy_get_ozone_absorption_fraction_scalar(ha: float, hb: float, dl: float, wavelengths: np.ndarray) -> np.ndarray:
    """Direct scalar transcription of getOzoneAbsorbtionFraction in legacy/src/airshower/scatter.c."""
    dl_km = dl * 1.0e-3
    h1 = max(ha, hb) * 1.0e-3
    h2 = min(ha, hb) * 1.0e-3
    dh = h1 - h2

    k1 = int(np.floor(h1))
    if k1 < 39:
        delta = h1 - float(k1)
        oz1 = (1.0 - delta) * OZONE_COLUMN_DEPTH_DU[k1] + delta * OZONE_COLUMN_DEPTH_DU[k1 + 1]
        dodh1 = (OZONE_COLUMN_DEPTH_DU[k1 + 1] - OZONE_COLUMN_DEPTH_DU[k1]) * 1.0e-3
    else:
        oz1 = 325.0
        dodh1 = 0.002

    k2 = int(np.floor(h2))
    if k2 < 39:
        delta = h2 - float(k2)
        oz2 = (1.0 - delta) * OZONE_COLUMN_DEPTH_DU[k2] + delta * OZONE_COLUMN_DEPTH_DU[k2 + 1]
        dodh2 = (OZONE_COLUMN_DEPTH_DU[k2 + 1] - OZONE_COLUMN_DEPTH_DU[k2]) * 1.0e-3
    else:
        oz2 = 325.0
        dodh2 = 0.002

    ozfac = (oz1 - oz2) * 1.0e-3
    dodh = 0.5 * (dodh1 + dodh2)

    fr = np.empty(len(wavelengths), dtype=np.float64)
    for i, wl in enumerate(wavelengths):
        ozab = np.exp(5.25 - 11.0 * (wl - 280.0) / 80.0)
        if dh < 0.1:
            arg = dodh * ozab * dl_km
        else:
            coslp = dh / dl_km
            arg = ozfac * ozab / coslp
        fr[i] = 1.0 - np.exp(-arg)
    return fr


def test_ozone_absorption_matches_legacy_scatter_c():
    """Verifies vectorized ozone absorption matches scatter.c across all altitude/path regimes."""
    wl = default_wavelength_bands()

    # Emission points covering:
    # 0: horizontal at 1.4 km (dh == 0)
    # 1: near-horizontal (dh = 50 m < 100 m)
    # 2: typical slanted shower segment (12 km -> 1.4 km)
    # 3: crossing 39 km ozone table top (45 km -> 1.4 km)
    # 4: above 39 km vertical/slanted (45 km -> 40 km)
    # 5: above 39 km horizontal (40 km -> 40 km)
    # 6: zero distance (coincident with mirror 0)
    emission_points = np.array([
        [0.0,     0.0,  1400.0],
        [0.0,     0.0,  1450.0],
        [0.0,     0.0, 12000.0],
        [0.0,     0.0, 45000.0],
        [0.0,     0.0, 45000.0],
        [0.0,     0.0, 40000.0],
        [10000.0, 0.0,  1400.0],
    ])
    mirror_centers = np.array([
        [10000.0, 0.0,  1400.0],
        [10000.0, 0.0, 40000.0],
    ])

    alt_a = emission_points[:, 2][:, np.newaxis]
    alt_b = mirror_centers[:, 2][np.newaxis, :]
    distances = np.linalg.norm(
        emission_points[:, np.newaxis, :] - mirror_centers[np.newaxis, :, :], axis=2
    )

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        fr_vec = Atmosphere.get_ozone_absorption_fraction(alt_a, alt_b, distances, wl)

    assert fr_vec.shape == (len(emission_points), len(mirror_centers), len(wl))
    assert np.all((fr_vec >= 0.0) & (fr_vec <= 1.0))

    for n in range(len(emission_points)):
        for m in range(len(mirror_centers)):
            expected = _legacy_get_ozone_absorption_fraction_scalar(
                emission_points[n, 2], mirror_centers[m, 2], distances[n, m], wl
            )
            np.testing.assert_allclose(fr_vec[n, m], expected, rtol=1e-12, atol=1e-15)

    # Zero-distance path has zero absorption
    np.testing.assert_array_equal(fr_vec[6, 0], 0.0)

    # Above 39 km slanted path (45 km -> 40 km) has zero absorption per scatter.c
    np.testing.assert_array_equal(fr_vec[4, 1], 0.0)

    # Above 39 km horizontal path (40 km -> 40 km, dl = 10 km) uses dodh = 0.002
    assert fr_vec[5, 1, 0] > 0.0


def test_ozone_absorption_symmetry():
    """Verifies swapping emission and receiver altitudes produces identical absorption."""
    wl = default_wavelength_bands()
    alt_a = np.array([[1500.0], [15000.0], [38500.0]])
    alt_b = np.array([[12000.0, 42000.0]])
    distances = np.hypot(np.abs(alt_a - alt_b), 8000.0)

    tau_ab = Atmosphere.ozone_optical_depth(alt_a, alt_b, distances, wl)
    tau_ba = Atmosphere.ozone_optical_depth(alt_b.T, alt_a.T, distances.T, wl)
    np.testing.assert_allclose(tau_ab, np.swapaxes(tau_ba, 0, 1), rtol=1e-14, atol=1e-15)


def test_atmosphere_get_transmission_includes_ozone():
    """Verifies Atmosphere.get_transmission combines Rayleigh, Mie, and ozone cleanly."""
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )

    wl = default_wavelength_bands()  # 252.5 .. 497.5 nm
    emission_points = np.array([
        [0.0, 0.0,  1400.0],   # horizontal to mirror
        [0.0, 0.0, 12000.0],   # slanted through troposphere
        [0.0, 0.0, 30000.0],   # slanted through stratosphere (ozone layer)
    ])
    mirror_centers = np.array([
        [10000.0, 0.0, 1400.0],
        [20000.0, 0.0, 1400.0],
    ])

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        trans = atmos.get_transmission(emission_points, mirror_centers, wl)

    assert trans.shape == (3, 2, 50)
    assert np.all(np.isfinite(trans))
    assert np.all((trans >= 0.0) & (trans <= 1.0))

    # Recompute Rayleigh + Mie alone to check ozone's multiplicative effect
    alt_a = emission_points[:, 2][:, np.newaxis]
    alt_b = mirror_centers[:, 2][np.newaxis, :]
    distances = np.linalg.norm(
        emission_points[:, np.newaxis, :] - mirror_centers[np.newaxis, :, :], axis=2
    )
    tau_ozone = atmos.ozone_optical_depth(alt_a, alt_b, distances, wl)

    # Strong UV ozone cutoff at 252.5 nm (idx 0): essentially opaque through stratosphere
    assert tau_ozone[2, 0, 0] > 100.0
    assert trans[2, 0, 0] == 0.0

    # At 302.5 nm (idx 10), ozone produces noticeable attenuation through the stratosphere
    assert 0.5 < tau_ozone[2, 0, 10] < 10.0

    # At 402.5 nm (idx 30), ozone is negligible
    assert tau_ozone[2, 0, 30] < 1e-4

    # Verify multiplicative equivalence with (1 - ozone_absorption_fraction)
    # where 1 - (1 - exp(-tau)) avoids float64 catastrophic cancellation
    ozone_frac = atmos.get_ozone_absorption_fraction(alt_a, alt_b, distances, wl)
    mask = tau_ozone < 5.0
    trans_no_ozone_masked = trans[mask] * np.exp(tau_ozone[mask])
    np.testing.assert_allclose(
        trans[mask], trans_no_ozone_masked * (1.0 - ozone_frac[mask]), rtol=1e-12
    )


if __name__ == "__main__":
    test_ozone_absorption_matches_legacy_scatter_c()
    test_ozone_absorption_symmetry()
    test_atmosphere_get_transmission_includes_ozone()
    print("All atmosphere ozone tests passed!")
