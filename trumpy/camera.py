from dataclasses import dataclass, field
from typing import Optional
import numpy as np

@dataclass
class OpticalLayer:
    """Represents a pane of glass, acrylic, or a UV filter in the optical path."""
    name: str
    thickness: float                # Thickness in meters
    refractive_index: float         # Can be a constant or a wavelength-dependent array
    transmittance: np.ndarray       # Wavelength-dependent transmission curve
    distance_from_pmt: float        # Position in the camera box

@dataclass
class CameraAssembly:
    """The focal plane and its protective/filtering layers."""
    pmt_vectors: np.ndarray         # shape (n_tubes, 3) pointing directions
    pmt_live_flags: np.ndarray      # shape (n_tubes,) boolean mask
    
    # List of optical layers (e.g., [ParaglasLayer, BG3FilterLayer])
    # HiRes might only have [UVFilterLayer]
    optical_layers: list[OpticalLayer] = field(default_factory=list)

    # Optional physical camera dimensions and PMT plane coordinates (from geofd / TGeom)
    width: float = 1.152            # Camera box width (m)
    height: float = 1.000           # Camera box height (m)
    depth: float = 0.400            # Camera box depth (m)
    fov_limit_rad: float = np.deg2rad(0.55)  # Half-angle acceptance per tube
    pmt_positions: Optional[np.ndarray] = None  # shape (n_tubes, 2) (xtube, ytube) in meters
    pmt_flat2flat: float = 0.060    # Hexagonal PMT flat-to-flat size (m)
    pmt_point2point: float = 0.0693 # Hexagonal PMT point-to-point size (m)

    @classmethod
    def default_ta_camera(cls, n_wavelengths: int = 1) -> "CameraAssembly":
        """
        Builds a standard 256-PMT (16x16 hexagonal grid) Telescope Array camera assembly
        with Paraglas window and BG3 filter layers matching initRayTrace.c.
        """
        n_rows, n_cols = 16, 16
        flat2flat = 0.061
        point2point = flat2flat / np.cos(np.deg2rad(30.0))
        dx = flat2flat
        dy = flat2flat * np.cos(np.deg2rad(30.0))

        rows, cols = np.meshgrid(np.arange(n_rows), np.arange(n_cols), indexing="ij")
        x_tube = (cols - (n_cols - 1) / 2.0 + 0.25 * ((rows % 2) * 2 - 1)) * dx
        y_tube = (rows - (n_rows - 1) / 2.0) * dy
        pmt_positions = np.column_stack([x_tube.ravel(), y_tube.ravel()])

        # Approximate pointing vectors from focal length ~ 3.0 m
        focal_length = 3.0
        dirs = np.column_stack([
            -pmt_positions[:, 0],
            -pmt_positions[:, 1],
            np.full(len(pmt_positions), focal_length),
        ])
        dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)

        paraglas = OpticalLayer(
            name="Paraglas",
            thickness=0.005,
            refractive_index=1.50,
            transmittance=np.full(n_wavelengths, 0.910642),
            distance_from_pmt=0.024,
        )
        bg3 = OpticalLayer(
            name="BG3",
            thickness=0.004,
            refractive_index=1.53,
            transmittance=np.full(n_wavelengths, 0.891514),
            distance_from_pmt=0.0,
        )

        return cls(
            pmt_vectors=dirs,
            pmt_live_flags=np.ones(len(pmt_positions), dtype=bool),
            optical_layers=[paraglas, bg3],
            width=1.152,
            height=1.000,
            depth=0.400,
            fov_limit_rad=np.deg2rad(0.55),
            pmt_positions=pmt_positions,
            pmt_flat2flat=flat2flat,
            pmt_point2point=point2point,
        )


# =====================================================================
# Legacy 50-Band TA Default Optical Efficiency Tables (252.5..497.5 nm)
# Ported from legacy/inc/mirref.h, paraglas.h, bg3.h, and pmt_qe.h
# =====================================================================

DEFAULT_OPTICS_WAVELENGTHS_NM = 250.0 + (np.arange(50, dtype=np.float64) + 0.5) * 5.0

# Mean mirror reflectivity across the 24 default TA mirrors (mirref_default[2][12][50])
DEFAULT_MIRROR_REFLECTIVITY_50 = np.array(
    [
        0.8103477305, 0.8238016704, 0.8370744345, 0.8497863762, 0.8612874200,
        0.8712752941, 0.8798821586, 0.8872810550, 0.8936277603, 0.8989074445,
        0.9029147454, 0.9058691440, 0.9084878851, 0.9109044031, 0.9123993299,
        0.9129431600, 0.9135494917, 0.9146714086, 0.9158138967, 0.9164723540,
        0.9162757455, 0.9152853311, 0.9140724502, 0.9130131864, 0.9121398671,
        0.9112006105, 0.9096609583, 0.9074893580, 0.9052660606, 0.9028134401,
        0.9010687720, 0.8989376415, 0.8974987393, 0.8965649651, 0.8947740956,
        0.8917223836, 0.8881864261, 0.8847596280, 0.8816918360, 0.8789919342,
        0.8764070588, 0.8735864452, 0.8701361625, 0.8661764619, 0.8624383078,
        0.8590580086, 0.8556343890, 0.8519505913, 0.8480846845, 0.8442099942,
    ],
    dtype=np.float64,
)

# Default Paraglas UV-transmitting camera window (paraglas_default[50] in paraglas.h)
DEFAULT_PARAGLAS_TRANS_50 = np.array(
    [
        0.0000000000000000e+00, 0.0000000000000000e+00, 7.8555999696254736e-02,
        1.8267399668693543e-01, 3.1897999644279479e-01, 4.8102599978446958e-01,
        6.2777400016784668e-01, 7.3592799901962280e-01, 8.0954200029373169e-01,
        8.5509399175643919e-01, 8.7817199230194087e-01, 8.8661400079727171e-01,
        8.9078799486160276e-01, 8.9523799419403072e-01, 8.9711401462554929e-01,
        8.9731998443603511e-01, 9.0204799175262451e-01, 9.1062400341033933e-01,
        9.1353398561477661e-01, 9.0930399894714353e-01, 9.0741798877716062e-01,
        9.1193000078201292e-01, 9.1861999034881592e-01, 9.2465200424194338e-01,
        9.3006600141525264e-01, 9.3369199037551875e-01, 9.3267600536346440e-01,
        9.2812399864196782e-01, 9.2596200704574583e-01, 9.2713198661804197e-01,
        9.2550799846649168e-01, 9.2044199705123897e-01, 9.1790199279785156e-01,
        9.2071199417114258e-01, 9.2652000188827510e-01, 9.3135799169540401e-01,
        9.3035398721694951e-01, 9.2422999143600459e-01, 9.2052201032638548e-01,
        9.2244199514389036e-01, 9.2500001192092896e-01, 0.0000000000000000e+00,
        0.0000000000000000e+00, 0.0000000000000000e+00, 0.0000000000000000e+00,
        0.0000000000000000e+00, 0.0000000000000000e+00, 0.0000000000000000e+00,
        0.0000000000000000e+00, 0.0000000000000000e+00,
    ],
    dtype=np.float64,
)

# Default BG3 UV filter transmission (bg3_default[50] in bg3.h)
DEFAULT_BG3_TRANS_50 = np.array(
    [
        3.4120400669053197e-03, 3.4707599505782130e-02, 9.9766600131988528e-02,
        1.9630399942398072e-01, 3.1111400127410888e-01, 4.2953000664711000e-01,
        5.3732598423957822e-01, 6.2710200548172002e-01, 6.9994800090789799e-01,
        7.5796999931335451e-01, 8.0323200225830083e-01, 8.3724200725555420e-01,
        8.6090998649597172e-01, 8.7624599933624270e-01, 8.8660601377487180e-01,
        8.9322601556777959e-01, 8.9462200403213499e-01, 8.9151399135589604e-01,
        8.8770399093627927e-01, 8.8624001741409297e-01, 8.8853999376296999e-01,
        8.9198601245880127e-01, 8.8957400321960445e-01, 8.7989200353622432e-01,
        8.6898000240325923e-01, 8.6072400808334348e-01, 8.5488398075103755e-01,
        8.4622000455856328e-01, 8.2434000968933108e-01, 7.7692600488662722e-01,
        7.3762600421905522e-01, 6.8387399911880498e-01, 6.2600799798965456e-01,
        5.6485199928283691e-01, 5.0124799609184267e-01, 4.3632799983024595e-01,
        3.7158199548721316e-01, 3.0853999853134156e-01, 2.4871599972248076e-01,
        1.9346599876880646e-01, 1.4392799735069275e-01, 1.0122659951448440e-01,
        6.6412400454282761e-02, 3.9721399545669556e-02, 2.0338999852538110e-02,
        7.3302400298416613e-03, 5.3909202106297018e-04, 0.0000000000000000e+00,
        0.0000000000000000e+00, 0.0000000000000000e+00,
    ],
    dtype=np.float64,
)

# Default PMT quantum efficiency (pmtmaxqe_default * pmtrelqe_default[50] in pmt_qe.h)
DEFAULT_PMT_MAX_QE = 2.5527082496856796e-01
DEFAULT_PMT_REL_QE_50 = np.array(
    [
        0.0000000000000000e+00, 0.0000000000000000e+00, 0.0000000000000000e+00,
        0.0000000000000000e+00, 3.1081453647330742e-01, 4.0308946338372259e-01,
        4.9756788654703371e-01, 5.9264456141834365e-01, 6.8284988847661909e-01,
        7.6160328995671500e-01, 8.2191821148962496e-01, 8.6353116890019066e-01,
        8.9448271693233272e-01, 9.1993619242741298e-01, 9.4031894532297977e-01,
        9.5648552692080691e-01, 9.7027340717512356e-01, 9.8161139823966936e-01,
        9.8791423940307133e-01, 9.8953086572571347e-01, 9.9063476551224339e-01,
        9.9269299419901813e-01, 9.9339094921882687e-01, 9.9293514749001066e-01,
        9.9496487132361677e-01, 9.9914538502394490e-01, 1.0000000000000000e+00,
        9.9621118925218877e-01, 9.9230842276598352e-01, 9.9031431408026827e-01,
        9.8949529302734351e-01, 9.8787864547994109e-01, 9.8498717515079759e-01,
        9.8125531043504299e-01, 9.7827125770119205e-01, 9.7528720496734089e-01,
        9.6859979237090410e-01, 9.5775321818306525e-01, 9.4650780952322722e-01,
        9.3612416858368686e-01, 9.2410248553829732e-01, 9.0851988199712419e-01,
        8.8877812747692952e-01, 8.6563924393668024e-01, 8.4137507666383438e-01,
        8.1795846713422260e-01, 7.9665701109868181e-01, 7.7719301440499011e-01,
        7.5760080954631981e-01, 7.3769524232563599e-01,
    ],
    dtype=np.float64,
)


@dataclass
class OpticalThroughput:
    """
    Wavelength-dependent photon-to-photoelectron optical throughput for a mirror/camera.
    Combines mirror reflectivity, optical filter/window transmittance, sensor QE,
    and an optional camera-box geometric shadow fraction.
    """
    mirror_reflectivity: np.ndarray     # shape (W,) or (M, W)
    filter_transmittance: np.ndarray    # shape (W,) (e.g., Paraglas * BG3)
    pmt_qe: np.ndarray                  # shape (W,) absolute quantum efficiency
    camera_shadow_fraction: float = 0.0

    def __post_init__(self):
        self.mirror_reflectivity = np.asarray(self.mirror_reflectivity, dtype=np.float64)
        self.filter_transmittance = np.atleast_1d(np.asarray(self.filter_transmittance, dtype=np.float64))
        self.pmt_qe = np.atleast_1d(np.asarray(self.pmt_qe, dtype=np.float64))
        self.camera_shadow_fraction = float(self.camera_shadow_fraction)
        if not (0.0 <= self.camera_shadow_fraction < 1.0):
            raise ValueError(
                f"camera_shadow_fraction must be in [0, 1), got {self.camera_shadow_fraction}"
            )

    def net_efficiency(self, n_mirrors: int) -> np.ndarray:
        """Returns (n_mirrors, W) net photon-to-PE reduction factor."""
        n_wl = self.filter_transmittance.shape[0]
        if self.pmt_qe.shape != (n_wl,):
            raise ValueError(
                f"pmt_qe shape {self.pmt_qe.shape} does not match filter_transmittance ({n_wl},)"
            )

        if self.mirror_reflectivity.ndim == 1:
            if self.mirror_reflectivity.shape != (n_wl,):
                raise ValueError(
                    f"mirror_reflectivity shape {self.mirror_reflectivity.shape} "
                    f"does not match n_wavelengths ({n_wl},)"
                )
            mir = np.broadcast_to(self.mirror_reflectivity[np.newaxis, :], (n_mirrors, n_wl))
        elif self.mirror_reflectivity.ndim == 2:
            if self.mirror_reflectivity.shape != (n_mirrors, n_wl):
                raise ValueError(
                    f"mirror_reflectivity shape {self.mirror_reflectivity.shape} "
                    f"does not match ({n_mirrors}, {n_wl})"
                )
            mir = self.mirror_reflectivity
        else:
            raise ValueError(
                f"mirror_reflectivity must be 1D or 2D, got ndim={self.mirror_reflectivity.ndim}"
            )

        unshadowed = 1.0 - self.camera_shadow_fraction
        return (
            unshadowed
            * mir
            * self.filter_transmittance[np.newaxis, :]
            * self.pmt_qe[np.newaxis, :]
        )

    @classmethod
    def default_ta(
        cls,
        wavelengths: np.ndarray,
        camera_shadow_fraction: float = 0.135,
        include_paraglas: bool = True,
        include_bg3: bool = True,
    ) -> "OpticalThroughput":
        """
        Builds the default TA optical throughput curve interpolated onto `wavelengths` (nm)
        using the legacy 50-band mirror reflectivity, Paraglas, BG3, and PMT QE tables.
        """
        wl = np.atleast_1d(np.asarray(wavelengths, dtype=np.float64))
        mir = np.interp(wl, DEFAULT_OPTICS_WAVELENGTHS_NM, DEFAULT_MIRROR_REFLECTIVITY_50, left=0.0, right=0.0)
        filt = np.ones_like(wl)
        if include_paraglas:
            filt = filt * np.interp(wl, DEFAULT_OPTICS_WAVELENGTHS_NM, DEFAULT_PARAGLAS_TRANS_50, left=0.0, right=0.0)
        if include_bg3:
            filt = filt * np.interp(wl, DEFAULT_OPTICS_WAVELENGTHS_NM, DEFAULT_BG3_TRANS_50, left=0.0, right=0.0)
        qe = DEFAULT_PMT_MAX_QE * np.interp(
            wl, DEFAULT_OPTICS_WAVELENGTHS_NM, DEFAULT_PMT_REL_QE_50, left=0.0, right=0.0
        )
        return cls(
            mirror_reflectivity=mir,
            filter_transmittance=filt,
            pmt_qe=qe,
            camera_shadow_fraction=camera_shadow_fraction,
        )

    @classmethod
    def flat(
        cls,
        n_wavelengths: int,
        efficiency: float = 0.20,
        camera_shadow_fraction: float = 0.0,
    ) -> "OpticalThroughput":
        """Constant scalar optical efficiency across all wavelength bands."""
        ones = np.ones(n_wavelengths, dtype=np.float64)
        return cls(
            mirror_reflectivity=ones,
            filter_transmittance=ones.copy(),
            pmt_qe=np.full(n_wavelengths, float(efficiency), dtype=np.float64),
            camera_shadow_fraction=camera_shadow_fraction,
        )

