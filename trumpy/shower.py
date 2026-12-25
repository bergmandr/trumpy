from dataclasses import dataclass
from typing import Callable, Union
import numpy as np


# Nerling et al. (2006) ionization loss rate parameters (from legacy/src/airshower/nerling.c:67-164)
# Maps DEDX_MODEL id -> (c1, c2, c3, c4, c5)
NERLING_DEDX_PARAMS = {
    1:  (3.90883,   1.05301,  9.91717, 2.41715,  0.13180),   # Default Nerling (1, 100, 100)
    2:  (3.41500,   1.28531,  5.04560, 2.22184,  0.23215),   # GH (0.1, 50, 50)
    3:  (0.82053,   0.77152,  8.40829, 2.41826,  0.09848),   # GH (0.1, 300, 700)
    4:  (0.1550,    0.2621,   1.240,   2.145,   -0.02735),   # DRB > 0.1 MeV
    5:  (0.2276,    0.5706,   2.140,   2.207,    0.1234),    # DRB > 1 MeV
    6:  (1.1150,    1.0869,   1.3191,  1.7858,   0.17499),   # SS > 1 MeV
    12: (129.249,   1.60964,  9.79053, 2.35824,  0.199557),  # EPOS-LHC
    13: (337.164,   1.66721, 10.9392,  2.36865,  0.189572),  # QGSJet II-03
    14: (159.899,   1.63203,  9.99531, 2.36229,  0.193587),  # QGSJet01c
    15: (390.457,   1.69574, 10.8641,  2.36977,  0.188803),  # QGSJet II-04
    16: (0.525561,  0.865884, 6.07073, 2.35392,  0.199020),  # SIBYLL 2.1
}

# Precomputed 64-node Gauss-Legendre quadrature on [0, 1] for exact GH energy normalization
_GL_X64, _GL_W64 = np.polynomial.legendre.leggauss(64)
_GL_U64 = 0.5 * (_GL_X64 + 1.0)
_GL_DU64 = 0.5 * _GL_W64


def shower_age(slant_depth: np.ndarray, xmax: float) -> np.ndarray:
    """
    Computes shower age s = 3 / (1 + 2 * Xmax / X) = 3 * X / (X + 2 * Xmax),
    returning 0 for non-positive slant depth.
    """
    x = np.asarray(slant_depth, dtype=np.float64)
    denom = x + 2.0 * float(xmax)
    safe_denom = np.where((x > 0.0) & (denom > 0.0), denom, 1.0)
    return np.where((x > 0.0) & (denom > 0.0), 3.0 * x / safe_denom, 0.0)


def nerling_alpha_eff(age: np.ndarray, dedx_model: int = 1) -> np.ndarray:
    """
    Vectorized port of getAlphaEff(s) in legacy/src/airshower/nerling.c:175-179.

    Returns the effective ionization energy loss rate alpha_eff(s) in MeV / (g/cm^2).
    (Note: legacy getAlphaEff multiplied by 1e6 to return eV/(g/cm^2); trumpy uses MeV.)
    """
    if dedx_model not in NERLING_DEDX_PARAMS:
        raise ValueError(
            f"Unknown dedx_model={dedx_model}; expected one of {sorted(NERLING_DEDX_PARAMS)}"
        )
    c1, c2, c3, c4, c5 = NERLING_DEDX_PARAMS[dedx_model]
    s = np.asarray(age, dtype=np.float64)
    return c1 / np.power(c2 + s, c3) + c4 + c5 * s


@dataclass
class GaisserHillasProfile:
    """Evaluates the longitudinal development of an air shower."""
    x0: float          # Depth of first interaction (g/cm^2)
    xmax: float        # Depth of maximum (g/cm^2)
    nmax: float        # Number of particles at maximum
    lambda_inv: float  # Attenuation length (g/cm^2)

    @property
    def L(self) -> float:
        """Auger Gaisser-Hillas width parameter L = sqrt((Xmax - X0) * lambda) in g/cm^2."""
        return float(np.sqrt(max(self.xmax - self.x0, 0.0) * self.lambda_inv))

    @property
    def R(self) -> float:
        """Auger Gaisser-Hillas asymmetry parameter R = sqrt(lambda / (Xmax - X0))."""
        dx = self.xmax - self.x0
        if dx <= 0.0:
            return 0.0
        return float(np.sqrt(self.lambda_inv / dx))

    def evaluate_particles(self, x: np.ndarray) -> np.ndarray:
        """
        Vectorized evaluation of the Gaisser-Hillas profile (matching gaisser-hillas.c).
        Returns 0 for depths <= x0.
        """
        x_arr = np.asarray(x, dtype=np.float64)
        n_particles = np.zeros_like(x_arr, dtype=np.float64)

        valid = x_arr > self.x0
        if not np.any(valid):
            return n_particles

        x_valid = x_arr[valid]
        dx_max = self.xmax - self.x0
        a = (x_valid - self.x0) / dx_max
        exponent = (self.xmax - x_valid + dx_max * np.log(a)) / self.lambda_inv
        n_particles[valid] = self.nmax * np.exp(exponent)
        return n_particles

    def evaluate_dedep(self, x: np.ndarray, avg_dedx_mev: float = 2.2) -> np.ndarray:
        """
        Approximates the energy deposit profile (MeV / g/cm^2) using a constant
        average energy loss rate.
        """
        return self.evaluate_particles(x) * avg_dedx_mev

    def evaluate_dedep_nerling(
        self, x: np.ndarray, dedx_model: int = 1
    ) -> np.ndarray:
        """
        Evaluates the energy deposit profile (MeV / g/cm^2) using the legacy
        Nerling age-dependent ionization loss rate alpha_eff(s).
        """
        x_arr = np.asarray(x, dtype=np.float64)
        nch = self.evaluate_particles(x_arr)
        age = shower_age(x_arr, self.xmax)
        return nch * nerling_alpha_eff(age, dedx_model=dedx_model)

    def calorimetric_energy_mev(self, dedx_model: int = 1) -> float:
        """
        Computes total calorimetric energy deposited in the physical atmosphere
        integral_{max(0, x0)}^{inf} N(X) * alpha_eff(s(X)) dX in MeV via
        two-panel 64-node Gauss-Legendre quadrature.
        """
        x_lo = max(0.0, float(self.x0))
        x_hi = float(self.xmax) + 25.0 * max(self.L, 50.0)
        if x_lo >= x_hi:
            return 0.0

        total = 0.0
        if x_lo < self.xmax:
            x1 = x_lo + (self.xmax - x_lo) * _GL_U64
            total += float(
                (self.xmax - x_lo)
                * np.dot(self.evaluate_dedep_nerling(x1, dedx_model=dedx_model), _GL_DU64)
            )
        panel_lo = max(x_lo, float(self.xmax))
        x2 = panel_lo + (x_hi - panel_lo) * _GL_U64
        total += float(
            (x_hi - panel_lo)
            * np.dot(self.evaluate_dedep_nerling(x2, dedx_model=dedx_model), _GL_DU64)
        )
        return total

    @classmethod
    def from_auger_lr(
        cls,
        xmax: float,
        L: float,
        R: float,
        energy_ev: float,
        dedx_model: int = 1,
        invisible_energy_fraction: Union[float, Callable[[float], float]] = 0.0,
    ) -> "GaisserHillasProfile":
        """
        Constructs a Gaisser-Hillas profile from the Auger (Xmax, L, R) parameters
        and normalizes Nmax so the total calorimetric energy deposited in the
        atmosphere equals (1 - f_inv) * energy_ev using Nerling's alpha_eff(s).

        Parameters
        ----------
        xmax : float
            Depth of shower maximum in g/cm^2 (must be > 0).
        L : float
            Auger width parameter in g/cm^2 (must be > 0).
        R : float
            Auger asymmetry parameter (must be > 0).
        energy_ev : float
            Primary shower energy in eV (must be > 0).
        dedx_model : int
            Nerling DEDX_MODEL identifier (default 1, matching legacy constants.h).
        invisible_energy_fraction : float or callable(log_e) -> float
            Fraction of primary energy carried by non-calorimetric particles
            (neutrinos/muons), in [0, 1). Default 0.0 (E_cal == energy_ev).
        """
        xmax = float(xmax)
        L = float(L)
        R = float(R)
        energy_ev = float(energy_ev)
        if xmax <= 0.0:
            raise ValueError(f"xmax must be positive, got {xmax}")
        if L <= 0.0:
            raise ValueError(f"L must be positive, got {L}")
        if R <= 0.0:
            raise ValueError(f"R must be positive, got {R}")
        if energy_ev <= 0.0:
            raise ValueError(f"energy_ev must be positive, got {energy_ev}")

        f_inv = (
            float(invisible_energy_fraction(np.log10(energy_ev)))
            if callable(invisible_energy_fraction)
            else float(invisible_energy_fraction)
        )
        if not (0.0 <= f_inv < 1.0):
            raise ValueError(f"invisible_energy_fraction must be in [0, 1), got {f_inv}")

        lambda_inv = L * R
        x0 = xmax - L / R
        unit_profile = cls(x0=x0, xmax=xmax, nmax=1.0, lambda_inv=lambda_inv)
        e_per_nmax_mev = unit_profile.calorimetric_energy_mev(dedx_model=dedx_model)
        if e_per_nmax_mev <= 0.0:
            raise ValueError(
                f"Unit Gaisser-Hillas profile produced non-positive energy integral "
                f"(xmax={xmax}, L={L}, R={R})"
            )

        e_cal_mev = (1.0 - f_inv) * (energy_ev * 1.0e-6)
        nmax = e_cal_mev / e_per_nmax_mev
        return cls(x0=x0, xmax=xmax, nmax=nmax, lambda_inv=lambda_inv)


def get_moliere_radius(density_kg_m3: np.ndarray) -> np.ndarray:
    """
    Calculates Moliere radius in air (meters), ported from getMoliereRadius in nkg.c.
    Note: legacy getDensityByAltitude returns g/cm^3 and multiplies by 100;
    in SI units (kg/m^3), density_g_cm3 * 100 == density_kg_m3 * 0.1.
    """
    c = 9.578947368  # (20 / 76) * 36.4 g/cm^2
    return c / (np.asarray(density_kg_m3) * 0.1)


def get_nkg_dr(
    ages: np.ndarray,
    molrads: np.ndarray,
    rp_uv: np.ndarray,
    n_pln: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    """
    Vectorized NKG lateral displacement from the shower axis, ported from getNKGdr in nkg.c.

    Parameters
    ----------
    ages : (N,) array of shower ages for each photon
    molrads : (N,) array of Moliere radii (m) for each photon
    rp_uv : (3,) unit vector along Rp in site coordinates
    n_pln : (3,) unit vector normal to shower-detector plane in site coordinates
    rng : numpy.random.Generator

    Returns
    -------
    disp : (N, 3) array of lateral 3D displacement vectors
    """
    ages = np.asarray(ages, dtype=np.float64)
    molrads = np.asarray(molrads, dtype=np.float64)
    n_rays = len(ages)
    if n_rays == 0:
        return np.zeros((0, 3), dtype=np.float64)

    disp = np.zeros((n_rays, 3), dtype=np.float64)
    valid = np.abs(ages) > 1e-12
    if not np.any(valid):
        return disp

    # Vectorized rejection sampling matching legacy getNKGdr:
    # r1, r2 ~ U(0, 1), rm = 3 * molrad * r1^(1/age), accept while r2 <= (1 + rm/molrad)^(age - 4.5)
    rm = np.zeros(n_rays, dtype=np.float64)
    pending = valid.copy()
    while np.any(pending):
        idx = np.flatnonzero(pending)
        r1 = rng.random(len(idx))
        r2 = rng.random(len(idx))
        age_sub = ages[idx]
        mol_sub = molrads[idx]

        rm_cand = 3.0 * mol_sub * np.power(np.clip(r1, 1e-30, None), 1.0 / age_sub)
        accept = r2 <= np.power(1.0 + rm_cand / np.clip(mol_sub, 1e-12, None), age_sub - 4.5)

        accepted_idx = idx[accept]
        rm[accepted_idx] = rm_cand[accept]
        pending[accepted_idx] = False

    phi = 2.0 * np.pi * rng.random(n_rays)
    x = rm * np.sin(phi)
    y = rm * np.cos(phi)

    disp[valid] = x[valid, np.newaxis] * n_pln[np.newaxis, :] + y[valid, np.newaxis] * rp_uv[np.newaxis, :]
    return disp
