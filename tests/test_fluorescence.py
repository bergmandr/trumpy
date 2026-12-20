import numpy as np

from trumpy.atmosphere import AerosolModel, Atmosphere, HydrostaticProfile
from trumpy.fluorescence import (
    FLASH_SPECTRUM_LINES,
    KakimotoYield,
    default_wavelength_bands,
)


# Reference binned line spectrum for 300-420 nm in 5 nm bins from flash.c:101-106
SEAN_FLASH_SPECTRUM_24 = np.array(
    [
        0.000000, 0.000000, 0.048073, 0.088875, 0.000000, 0.011127,
        0.003710, 0.261339, 0.000000, 0.001998, 0.060770, 0.163908,
        0.000000, 0.008133, 0.017262, 0.054351, 0.097574, 0.000000,
        0.121825, 0.039942, 0.000000, 0.020684, 0.000429, 0.000000,
    ],
    dtype=np.float64,
)


def test_kakimoto_fy_by_mev_limits():
    """Verifies sea-level and vacuum limits documented in legacy flash.c."""
    model = KakimotoYield()

    # Sea-level reference from flash.c:139-140: rho ~ 1.25 kg/m^3, T ~ 300 K -> ~15.3 photons/MeV
    fy_sea = model.kakimoto_fy_by_mev(1.25, 300.0)
    expected_sea = (
        10.0
        * (
            89.0 / (1.0 + 1.25 * 1.85 * np.sqrt(300.0))
            + 55.0 / (1.0 + 1.25 * 6.50 * np.sqrt(300.0))
        )
        / 1.668
    )
    np.testing.assert_allclose(fy_sea, expected_sea, rtol=1e-12)
    assert abs(fy_sea - 15.323) < 0.01

    # Vacuum limit from flash.c:140-141: rho = 0 -> 863.309... photons/MeV
    fy_vac = model.kakimoto_fy_by_mev(np.array([0.0, 0.0]), np.array([200.0, 300.0]))
    np.testing.assert_allclose(fy_vac, 10.0 * (89.0 + 55.0) / 1.668, rtol=1e-12)
    assert abs(fy_vac[0] - 863.31) < 0.01

    # Lower density means less collisional quenching -> higher yield per MeV
    rhos = np.array([1.225, 0.5, 0.1, 0.01])
    temps = np.full_like(rhos, 288.15)
    fys = model.kakimoto_fy_by_mev(rhos, temps)
    assert np.all(np.diff(fys) > 0.0)


def test_flash_spectrum_matches_legacy_table():
    """Verifies flash_spectrum matches Sean's 5 nm binned spectrum in flash.c."""
    model = KakimotoYield()

    # 24 bands of 5 nm from 300 to 420 nm (centers 302.5 .. 417.5 nm)
    wl_24 = default_wavelength_bands(lambda_min_nm=300.0, dlambda_nm=5.0, n_bands=24)
    spec_24 = model.flash_spectrum(wl_24)
    assert spec_24.shape == (24,)
    np.testing.assert_allclose(spec_24, SEAN_FLASH_SPECTRUM_24, atol=1e-12)

    # Full 50-band legacy TRUMP grid (250 to 500 nm in 5 nm steps)
    wl_50 = default_wavelength_bands()
    spec_50 = model.flash_spectrum(wl_50)
    assert spec_50.shape == (50,)
    # Bins 10..33 correspond to 300..420 nm
    np.testing.assert_allclose(spec_50[10:34], SEAN_FLASH_SPECTRUM_24, atol=1e-12)
    np.testing.assert_allclose(spec_50[:10], 0.0, atol=1e-15)
    np.testing.assert_allclose(spec_50[34:], 0.0, atol=1e-15)
    np.testing.assert_allclose(np.sum(spec_50), np.sum(FLASH_SPECTRUM_LINES[:, 1]), atol=1e-12)

    # Normalization over [300, 400) nm matches flash.c:205-206
    in_300_400 = (wl_50 >= 300.0) & (wl_50 < 400.0)
    np.testing.assert_allclose(np.sum(spec_50[in_300_400]), model.flash_normalization, atol=1e-12)
    np.testing.assert_allclose(model.flash_normalization, 0.978887, atol=1e-12)


def test_flash_spectrum_single_band_and_explicit_width():
    """Verifies broadband single-band fallback and explicit bin_width behavior."""
    model = KakimotoYield()

    # Single band with no bin_width -> integrated broadband weight
    broad = model.flash_spectrum(np.array([350.0]))
    assert broad.shape == (1,)
    np.testing.assert_allclose(broad[0], np.sum(FLASH_SPECTRUM_LINES[:, 1]), atol=1e-12)

    # Single band with explicit 5 nm bin width around 337.5 nm -> [335, 340) picks up 337.1 nm line
    narrow = model.flash_spectrum(np.array([337.5]), bin_width=5.0)
    np.testing.assert_allclose(narrow, [0.261339], atol=1e-12)

    # Explicit bin_width on 352.5 nm -> [350, 355) includes 350.0 and 353.7 lines
    narrow_352 = model.flash_spectrum(np.array([352.5]), bin_width=5.0)
    np.testing.assert_allclose(narrow_352, [0.002996 + 0.057774], atol=1e-12)


def test_yield_per_mev_shape_and_normalization():
    """Verifies (N, W) output shape and 300-400 nm Kakimoto normalization."""
    model = KakimotoYield()
    wl = default_wavelength_bands()
    rho = np.array([1.225, 0.736, 0.413, 0.088])
    temp = np.array([288.15, 255.65, 223.15, 216.66])

    y = model.yield_per_mev(rho, temp, wl)
    assert y.shape == (4, 50)
    assert np.all(y >= 0.0)

    # Sum over 300-400 nm must recover kakimoto_fy_by_mev(rho, temp) exactly
    in_300_400 = (wl >= 300.0) & (wl < 400.0)
    expected_fy = model.kakimoto_fy_by_mev(rho, temp)
    np.testing.assert_allclose(np.sum(y[:, in_300_400], axis=1), expected_fy, rtol=1e-12)

    # Total across all 50 bands equals expected_fy / flash_normalization (matches flash.c)
    np.testing.assert_allclose(
        np.sum(y, axis=1),
        expected_fy * np.sum(FLASH_SPECTRUM_LINES[:, 1]) / model.flash_normalization,
        rtol=1e-12,
    )


def test_atmosphere_get_fluorescence_yield():
    """Verifies Atmosphere.get_fluorescence_yield produces real [N, W] photon arrays."""
    atmos = Atmosphere(
        profile=HydrostaticProfile(),
        aerosol=AerosolModel(hal=25000.0, scale_height=1000.0, ref_wavelength=355.0),
        fy_model=KakimotoYield(),
    )

    altitudes = np.linspace(1400.0, 20000.0, 15)
    dedep = np.linspace(1e8, 5e9, 15)  # MeV per segment
    wavelengths = default_wavelength_bands()

    photons = atmos.get_fluorescence_yield(altitudes, dedep, wavelengths)
    assert photons.shape == (15, 50)
    assert np.all(np.isfinite(photons))
    assert np.all(photons >= 0.0)

    # Brightest band at every altitude should be the 335-340 nm band (center 337.5 nm, idx 17)
    peak_band_indices = np.argmax(photons, axis=1)
    assert np.all(peak_band_indices == 17)
    assert wavelengths[17] == 337.5

    # Cross-check directly against profile + KakimotoYield
    rho = atmos.get_density(altitudes)
    temp = atmos.get_temperature(altitudes)
    in_300_400 = (wavelengths >= 300.0) & (wavelengths < 400.0)
    expected_300_400 = atmos.fy_model.kakimoto_fy_by_mev(rho, temp) * dedep
    np.testing.assert_allclose(
        np.sum(photons[:, in_300_400], axis=1), expected_300_400, rtol=1e-12
    )

    # Zero energy deposit produces zero photons
    zero_photons = atmos.get_fluorescence_yield(altitudes, np.zeros_like(dedep), wavelengths)
    np.testing.assert_array_equal(zero_photons, 0.0)


if __name__ == "__main__":
    test_kakimoto_fy_by_mev_limits()
    test_flash_spectrum_matches_legacy_table()
    test_flash_spectrum_single_band_and_explicit_width()
    test_yield_per_mev_shape_and_normalization()
    test_atmosphere_get_fluorescence_yield()
    print("All fluorescence tests passed!")
