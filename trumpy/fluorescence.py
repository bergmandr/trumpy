from typing import Optional, Protocol
import numpy as np


# Kakimoto et al., NIMA 372 (1996) 527 parameters (from legacy flash.c)
KAKIMOTO_A1 = 89.0      # m^2 / kg
KAKIMOTO_B1 = 1.85      # m^3 / (kg K^0.5)
KAKIMOTO_A2 = 55.0      # m^2 / kg
KAKIMOTO_B2 = 6.50      # m^3 / (kg K^0.5)
KAKIMOTO_DEDX = 1.668   # MeV / (g/cm^2), from MCRU::newlight

# FLASH line spectrum at 155 Torr: [wavelength_nm, relative_intensity]
# Sean's extraction of Fig. 9 from Abbasi et al., Astropart. Phys. 29 (2008) 77
# (from legacy/src/airshower/flash.c)
FLASH_SPECTRUM_LINES = np.array(
    [
        [311.7, 0.005133],
        [313.6, 0.042940],
        [315.9, 0.088875],
        [328.5, 0.011127],
        [330.9, 0.001427],
        [333.9, 0.002283],
        [337.1, 0.261339],
        [346.9, 0.001998],
        [350.0, 0.002996],
        [353.7, 0.057774],
        [357.7, 0.163908],
        [367.2, 0.008133],
        [371.1, 0.017262],
        [375.6, 0.054351],
        [380.5, 0.097574],
        [391.4, 0.116546],
        [394.3, 0.005279],
        [399.8, 0.039942],
        [405.9, 0.020684],
        [414.1, 0.000429],
        [420.1, 0.000000],
    ],
    dtype=np.float64,
)

# Legacy TRUMP wavelength grid defaults (constants.h: LAMBDA0=250 nm, DLAMBDA=5 nm, NWAVELEN_BANDS=50)
DEFAULT_WAVELENGTH_MIN_NM = 250.0
DEFAULT_WAVELENGTH_STEP_NM = 5.0
DEFAULT_N_WAVELENGTH_BANDS = 50


def default_wavelength_bands(
    lambda_min_nm: float = DEFAULT_WAVELENGTH_MIN_NM,
    dlambda_nm: float = DEFAULT_WAVELENGTH_STEP_NM,
    n_bands: int = DEFAULT_N_WAVELENGTH_BANDS,
) -> np.ndarray:
    """Returns the default wavelength band centers (nm) matching legacy TRUMP."""
    return lambda_min_nm + (np.arange(n_bands, dtype=np.float64) + 0.5) * dlambda_nm


class FluorescenceModel(Protocol):
    def yield_per_mev(
        self, density: np.ndarray, temperature: np.ndarray, wavelengths: np.ndarray
    ) -> np.ndarray:
        """
        Returns the number of photons produced per MeV of energy deposit.
        density: (N,) array of local atmospheric densities (kg/m^3)
        temperature: (N,) array of local atmospheric temperatures (K)
        wavelengths: (W,) array of wavelength band centers (nm)
        Returns: (N, W) array of photon yields (photons / MeV)
        """
        ...


class KakimotoYield:
    """
    Kakimoto fluorescence yield parameterization combined with the FLASH
    fluorescence line spectrum, ported from legacy/src/airshower/flash.c.
    """

    def __init__(
        self,
        a1: float = KAKIMOTO_A1,
        b1: float = KAKIMOTO_B1,
        a2: float = KAKIMOTO_A2,
        b2: float = KAKIMOTO_B2,
        dedx: float = KAKIMOTO_DEDX,
        spectrum_lines: np.ndarray = FLASH_SPECTRUM_LINES,
        bin_width: Optional[float] = None,
    ):
        self.a1 = float(a1)
        self.b1 = float(b1)
        self.a2 = float(a2)
        self.b2 = float(b2)
        self.dedx = float(dedx)
        self.bin_width = bin_width

        lines = np.asarray(spectrum_lines, dtype=np.float64)
        if lines.ndim != 2 or lines.shape[1] != 2:
            raise ValueError(f"spectrum_lines must have shape (L, 2), got {lines.shape}")
        self.line_wavelengths = lines[:, 0].copy()
        self.line_weights = lines[:, 1].copy()

        # Kakimoto total yield is normalized to the 300-400 nm wavelength band
        # (flash.c:205-206)
        in_norm_band = (self.line_wavelengths >= 300.0) & (self.line_wavelengths < 400.0)
        self.flash_normalization = float(np.sum(self.line_weights[in_norm_band]))
        if self.flash_normalization <= 0.0:
            raise ValueError("FLASH spectrum normalization over [300, 400) nm must be positive")

    def kakimoto_fy_by_mev(
        self, density: np.ndarray, temperature: np.ndarray
    ) -> np.ndarray:
        """
        Vectorized port of kakimotoFYByMeV(rho, T) from flash.c.

        Parameters
        ----------
        density : array-like
            Local air density in kg/m^3.
        temperature : array-like
            Local air temperature in K.

        Returns
        -------
        np.ndarray
            Total fluorescence yield in photons/MeV over the 300-400 nm band.
        """
        rho = np.asarray(density, dtype=np.float64)
        temp = np.asarray(temperature, dtype=np.float64)
        sqrt_t = np.sqrt(temp)
        a = self.a1 / (1.0 + rho * self.b1 * sqrt_t)
        b = self.a2 / (1.0 + rho * self.b2 * sqrt_t)
        return 10.0 * (a + b) / self.dedx

    def flash_spectrum(
        self, wavelengths: np.ndarray, bin_width: Optional[float] = None
    ) -> np.ndarray:
        """
        Bins the FLASH fluorescence line spectrum into the requested wavelength
        bands, matching the auto-binning in getFluorescenceYieldByMeV (flash.c).

        Parameters
        ----------
        wavelengths : (W,) array-like
            Strictly increasing wavelength band centers in nm.
        bin_width : float, optional
            Explicit bin width in nm (overrides self.bin_width). If omitted and
            len(wavelengths) >= 2, contiguous half-open bin edges [lo, hi) are
            inferred from adjacent band-center midpoints. If len(wavelengths) == 1
            and no bin_width is set, the single band represents the integrated
            broadband spectrum.

        Returns
        -------
        np.ndarray
            (W,) array of binned FLASH spectral weights.
        """
        wl = np.atleast_1d(np.asarray(wavelengths, dtype=np.float64))
        if wl.ndim != 1:
            raise ValueError(f"wavelengths must be 1D, got shape {wl.shape}")

        n_bands = wl.shape[0]
        if n_bands == 0:
            return np.zeros(0, dtype=np.float64)

        width = self.bin_width if bin_width is None else bin_width

        if n_bands == 1 and width is None:
            return np.array([np.sum(self.line_weights)], dtype=np.float64)

        if n_bands >= 2 and np.any(np.diff(wl) <= 0.0):
            raise ValueError("wavelengths must be strictly increasing")

        if width is not None:
            if width <= 0.0:
                raise ValueError(f"bin_width must be positive, got {width}")
            lo = wl - 0.5 * width
            hi = wl + 0.5 * width
            in_bin = (self.line_wavelengths[:, np.newaxis] >= lo[np.newaxis, :]) & (
                self.line_wavelengths[:, np.newaxis] < hi[np.newaxis, :]
            )
            return self.line_weights @ in_bin.astype(np.float64)

        # Infer contiguous half-open bin edges [edges[k], edges[k+1]) from band centers
        edges = np.empty(n_bands + 1, dtype=np.float64)
        edges[0] = wl[0] - 0.5 * (wl[1] - wl[0])
        edges[1:-1] = 0.5 * (wl[:-1] + wl[1:])
        edges[-1] = wl[-1] + 0.5 * (wl[-1] - wl[-2])

        idx = np.searchsorted(edges, self.line_wavelengths, side="right") - 1
        valid = (idx >= 0) & (idx < n_bands)
        spectrum = np.zeros(n_bands, dtype=np.float64)
        np.add.at(spectrum, idx[valid], self.line_weights[valid])
        return spectrum

    def yield_per_mev(
        self, density: np.ndarray, temperature: np.ndarray, wavelengths: np.ndarray
    ) -> np.ndarray:
        """
        Computes fluorescence yield per MeV per wavelength band, matching
        getFluorescenceYieldByMeV in legacy/src/airshower/flash.c.

        Parameters
        ----------
        density : (N,) array-like
            Local atmospheric densities in kg/m^3.
        temperature : (N,) array-like
            Local atmospheric temperatures in K.
        wavelengths : (W,) array-like
            Wavelength band centers in nm.

        Returns
        -------
        np.ndarray
            (N, W) array of photon yields in photons / MeV.
        """
        rho = np.atleast_1d(np.asarray(density, dtype=np.float64))
        temp = np.atleast_1d(np.asarray(temperature, dtype=np.float64))
        if rho.shape != temp.shape:
            raise ValueError(
                f"density and temperature must have the same shape, got {rho.shape} and {temp.shape}"
            )

        fy = self.kakimoto_fy_by_mev(rho, temp) / self.flash_normalization
        spectrum = self.flash_spectrum(wavelengths)
        return fy[:, np.newaxis] * spectrum[np.newaxis, :]
