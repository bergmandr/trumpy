# `trumpy` Development Status

This document summarizes the current status of the `trumpy` Python port relative to the legacy C `trump` codebase, along with the roadmap for the next major subsystems to port.

---

## 1. Current Module Status

| Python Module | Legacy C Equivalent(s) | Current Status |
| :--- | :--- | :--- |
| [`trumpy/simulation.py`](trumpy/simulation.py) | [`trump.c`](trumpy/legacy/bin/trump.c), [`control.h`](trumpy/legacy/inc/control.h) | **Core loop implemented with fluorescence, Cherenkov, & truth metadata.** Defines protocols (`TrackSource`, `RunSchedule`, `AtmosphereModel`, `Experiment`) and orchestrates the event loop returning an Awkward `ak.Array` (including `zenith`, `impact_v`, `track_uv`, `xmax`, and `readout`). Populates `track.nfl`, `track.pcv`, and `track.ncv`, evaluates midpoint transmission, and forwards transmission/atmosphere to `Experiment.trace_photons` when supported. Currently assumes a single `Experiment`. |
| [`trumpy/track.py`](trumpy/track.py) | [`track.h`](trumpy/legacy/inc/track.h), [`airshower.h`](trumpy/legacy/inc/airshower.h), [`fdsite.h`](trumpy/legacy/inc/fdsite.h), [`acpttrack.h`](trumpy/legacy/inc/acpttrack.h) | **Data structures ported (SoA).** `Track` (including `midpoints`, `height`, `altitude`, `position`, `length`, optional `xmax`/`profile`), `ObservedTrack` (with `n_fl`, `n_cv_dir`, `n_cv_mie`, `n_cv_ray` and site geometry), and `PETimes` are implemented and wired into [`trumpy/telescope.py`](trumpy/telescope.py), [`trumpy/lightweight.py`](trumpy/lightweight.py), and [`trumpy/simulation.py`](trumpy/simulation.py). |
| [`trumpy/shower.py`](trumpy/shower.py) | [`gaisser-hillas.c`](trumpy/legacy/src/toolbox/gaisser-hillas.c), [`nerling.c`](trumpy/legacy/src/airshower/nerling.c), [`nkg.c`](trumpy/legacy/src/airshower/nkg.c) | **Implemented (parametric GH + Nerling dE/dX + NKG).** `GaisserHillasProfile` (standard and Auger `(Xmax, L, R)` factory with exact calorimetric energy normalization), vectorized `nerling_alpha_eff` (`DEDX_MODEL` 1..6, 12..16), `shower_age`, `get_moliere_radius`, and `get_nkg_dr`. Missing shower library file reader ([`showerlib.c`](trumpy/legacy/src/airshower/showerlib.c)). |
| [`trumpy/generator.py`](trumpy/generator.py) | [`airshower.c`](trumpy/legacy/src/airshower/airshower.c), [`track.c`](trumpy/legacy/src/airshower/track.c) | **Implemented (flat-earth MC + Auger L/R).** `CircleImpactRegion`, `PolygonImpactRegion`, `FlatEarthGeometry` (behind extensible `EarthGeometry` protocol), `AugerLRProfileSampler` (behind `ProfileSampler` protocol), and `AirShowerGenerator` (`sin*cos` isotropic directions, monoenergetic/flat/power-law energy, grammage-stepped `Track`, aperture helpers). Tested in [`tests/test_generator.py`](tests/test_generator.py). |
| [`trumpy/atmosphere.py`](trumpy/atmosphere.py) | [`atmosphere-withdb.c`](trumpy/legacy/src/airshower/atmosphere-withdb.c), [`scatter.c`](trumpy/legacy/src/airshower/scatter.c), [`track.c`](trumpy/legacy/src/airshower/track.c) | **Implemented.** `AtmosphericProfile`, `GDASProfile`, `HydrostaticProfile`, `AerosolModel`, and `Atmosphere` provide cubic splines, monotone inverse `get_altitude_from_grammage`, vectorized Rayleigh + Mie + ozone transmission (`get_transmission`, `ozone_optical_depth`, `get_ozone_absorption_fraction`), Mie/Rayleigh scattering fractions and phase functions, fluorescence yields, and Cherenkov beam propagation (`get_cherenkov_production`). Tested in [`tests/test_atmosphere.py`](tests/test_atmosphere.py). |
| [`trumpy/fluorescence.py`](trumpy/fluorescence.py) | [`flash.c`](trumpy/legacy/src/airshower/flash.c), [`flash.h`](trumpy/legacy/inc/flash.h) | **Implemented.** `FluorescenceModel` protocol, `default_wavelength_bands()` (50 bands of 5 nm, 250–500 nm), and `KakimotoYield` (`kakimoto_fy_by_mev`, `flash_spectrum`, `yield_per_mev`) matching `flash.c`. Tested in [`tests/test_fluorescence.py`](tests/test_fluorescence.py). |
| [`trumpy/cherenkov.py`](trumpy/cherenkov.py) | [`nerling.c`](trumpy/legacy/src/airshower/nerling.c), [`nerling.h`](trumpy/legacy/inc/nerling.h) | **Implemented.** `CherenkovModel` protocol and vectorized `NerlingCherenkov` (air refractivity $\delta$, threshold energy, differential electron spectrum, 48-node Gauss-Legendre Cherenkov integral, Frank-Tamm `cv_spectrum`, `photon_increment_rate`, and `phase_function` supporting both `CVPHASE_TRADITIONAL` and Nerling Eq. 21). Tested in [`tests/test_cherenkov.py`](tests/test_cherenkov.py). |
| [`trumpy/telescope.py`](trumpy/telescope.py) & [`trumpy/camera.py`](trumpy/camera.py) | [`fdsite.c`](trumpy/legacy/src/raytrace/fdsite.c), [`acpttrack.c`](trumpy/legacy/src/raytrace/acpttrack.c), [`doRayTrace.c`](trumpy/legacy/src/raytrace/doRayTrace.c), [`mirref.h`](trumpy/legacy/inc/mirref.h), [`paraglas.h`](trumpy/legacy/inc/paraglas.h), [`bg3.h`](trumpy/legacy/inc/bg3.h), [`pmt_qe.h`](trumpy/legacy/inc/pmt_qe.h) | **Implemented for `FDSite` & shared optical throughput.** Vectorized site geometry utilities, `FDSite` (`get_observed_track`, `do_ray_trace`, `get_accepted_track`, `trace_photons`, `process_electronics`), `CameraAssembly.default_ta_camera()`, and 50-band default TA `OpticalThroughput` tables (`mirref`, Paraglas, BG3, PMT QE + shadow fraction). Tested in [`tests/test_telescope.py`](tests/test_telescope.py), [`tests/test_cherenkov.py`](tests/test_cherenkov.py), and [`tests/test_lightweight.py`](tests/test_lightweight.py). |
| [`trumpy/lightweight.py`](trumpy/lightweight.py) | *(new lightweight mode)* | **Implemented.** `LightweightSiteGeometry` (`from_single_aperture` wide rectangular FOV and `from_mirror_ring` overlapping square-ish mirrors), 1D SDP linear-pixel track projection (`MirrorPixelTrack`, `LinearPixelResponse`), pluggable photon-flux triggers (`SNRContiguousTrigger`, `PEThresholdTrigger`), and `LightweightSite` `Experiment` adapter. Tested in [`tests/test_lightweight.py`](tests/test_lightweight.py) and demonstrated in [`example_lightweight.py`](example_lightweight.py). |
| [`trumpy/optics.py`](trumpy/optics.py) | [`trace.c`](trumpy/legacy/src/raytrace/trace.c), [`shadow.c`](trumpy/legacy/src/raytrace/shadow.c), [`hitMirror.c`](trumpy/legacy/src/raytrace/hitMirror.c), [`camera.c`](trumpy/legacy/src/raytrace/camera.c) | **Vectorized primitives implemented.** Includes `mirror_intersection`, `reflect_and_blur`, `map_to_pmts`, `is_within_aperture`, shadow checks, `snell_shift`, and `pmt_detect_hex`. Missing PMT QE/uniformity maps (`pmtQE`). |
| [`trumpy/electronics.py`](trumpy/electronics.py) | [`taelectronics.c`](trumpy/legacy/src/fadctel/taelectronics.c), [`tlelectronics.h`](trumpy/legacy/inc/tlelectronics.h) | **TA FADC digitization implemented; hardware triggers deferred.** `TAFADCFrontEnd.digitize` and `generate_ta_impulse_response` work (used in [`example_run.py`](example_run.py)); full hardware trigger logic (`simTATriggerResponse`) is deferred in favor of a lightweight photon-flux trigger. |

---

## 2. Next Major Subsystems to Port

### Priority 1: Detector / `FDSite` (`Experiment`) & Ray-Tracing Orchestrator (`fdsite.c` + `acpttrack.c` + `doRayTrace.c`)
Currently, low-level optical primitives exist in [`trumpy/optics.py`](trumpy/optics.py) and detector dataclasses exist in [`trumpy/telescope.py`](trumpy/telescope.py), [`trumpy/camera.py`](trumpy/camera.py), and [`trumpy/electronics.py`](trumpy/electronics.py), but they are not yet connected into a concrete `Experiment` (`FDSite`) implementation:
1. **[`fdsite.c`](trumpy/legacy/src/raytrace/fdsite.c) (`getObservedTrack`, `applyEvsRpCut`):**
   - Transform `Track` from CLF coordinates into site/camera coordinates (`ObservedTrack`).
   - Compute $R_p$, $\psi$, viewing angles, mirror field-of-view culling ($\cos\theta > \cos 15^\circ$), solid-angle geometric factor $A \cos\theta / (4\pi r^2)$, and fast $E$ vs. $R_p$ cuts (`passes_fast_cuts`).
2. **[`acpttrack.c`](trumpy/legacy/src/raytrace/acpttrack.c) (`getAcceptedTrack`) & [`doRayTrace.c`](trumpy/legacy/src/raytrace/doRayTrace.c) (`doRayTrace`):**
   - Take `ObservedTrack`, apply wavelength reduction factors (`reductFactor`: mirror reflectivity $\times$ Paraglas $\times$ BG3 $\times$ PMT QE), Poisson-sample photon counts per segment/mirror, spread emission points along the segment and transversely via NKG ([`nkg.c`](trumpy/legacy/src/airshower/nkg.c)), invoke the vectorized ray tracer ([`trumpy/optics.py`](trumpy/optics.py)), compute arrival times (`tgen + ray.time`), and output the jagged `PETimes` (`ak.Array`) per camera and PMT.

### Priority 2: Concrete `TrackSource` / Air Shower Builder (`airshower.c` + `track.c` + `nerling.c` + `nkg.c`)
Replace the mock `VerticalShowerGenerator` in [`example_run.py`](example_run.py) with a physical track builder ([`track.c`](trumpy/legacy/src/airshower/track.c) `buildTrackGeom` and `fillTrackLight`, plus [`airshower.c`](trumpy/legacy/src/airshower/airshower.c) `createAirShower`):
- Randomly sample $E$, zenith, azimuth, and core impact position (`AirShowerGenerator`).
- Step along the track in grammage increments ($1\text{ g/cm}^2$), computing segment lengths `dlseg`, density-weighted midpoints `dlmid`, Molière radius `molrad`, Nerling energy deposit `dedep` ([`nerling.c`](trumpy/legacy/src/airshower/nerling.c)), and Cherenkov beam production/scattering (`pcv`, `ncv`).

### Priority 3: Real Fluorescence & Cherenkov Physics (`flash.c` + `scatter.c`)
- Port the FLASH / Kakimoto spectrum and collisional quenching from [`flash.c`](trumpy/legacy/src/airshower/flash.c) into [`trumpy/fluorescence.py`](trumpy/fluorescence.py) (replacing the dummy `5.0` yield in `KakimotoYield`), and initialize the Rayleigh reference attributes in [`trumpy/atmosphere.py`](trumpy/atmosphere.py).
- Add Direct, Rayleigh-scattered, and Mie-scattered Cherenkov light ([`track.c`](trumpy/legacy/src/airshower/track.c), [`fdsite.c`](trumpy/legacy/src/raytrace/fdsite.c), [`scatter.c`](trumpy/legacy/src/airshower/scatter.c)) to populate `ObservedTrack` (`n_cv_dir`, `n_cv_mie`, `n_cv_ray`).

### Priority 4: Hardware Trigger Simulator (`taelectronics.c` / `trigger-simulator.h`)
- Port the TA trigger recognition (`simTATriggerResponse` / `fadcSig` / 5-tube & 3-tube patterns in [`taelectronics.c`](trumpy/legacy/src/fadctel/taelectronics.c)) into [`trumpy/electronics.py`](trumpy/electronics.py) so `process_electronics` evaluates hardware trigger conditions rather than returning `is_triggered = True`.

---

## 3. Priority 1 Implementation: Detector Site (`FDSite`), `PETimes`, & Ray-Tracing Orchestrator (November 18, 2026)

### Summary of Changes

1. **`PETimes` & `ObservedTrack` ([`trumpy/track.py`](trumpy/track.py))**
   - Added `@dataclass class PETimes` mirroring [`acpttrack.h`](trumpy/legacy/inc/acpttrack.h) (`t1`, `t2`, `nmir`, `mir`, jagged `t` and `n` Awkward arrays, plus `.for_camera(cam_id)`).
   - Extended `ObservedTrack` with optional site-coordinate geometry fields (`uv`, `rimp`, `local_vsite`, `local_vmir`, `t_gen`, `cos_the`, `geo_factor`, `dtheta`, `in_fov`).

2. **Site Geometry & Ray-Tracing Orchestrator ([`trumpy/telescope.py`](trumpy/telescope.py))**
   - **Vectorized [`fdsite.c`](trumpy/legacy/src/raytrace/fdsite.c) routines** using NumPy and `scipy.spatial.transform.Rotation`:
     - `get_sdpn_vector`, `get_rp_origin`, `get_observed_track_origin`, `get_rp_vector`, `get_psi_angle`, `get_zenith_angle`, `get_viewing_angles`, and `apply_e_vs_rp_cut`.
   - **`FDSite` (`Experiment` implementation):**
     - `passes_fast_cuts(track)`: computes $R_p$ via `get_rp_vector` and evaluates `apply_e_vs_rp_cut`.
     - `get_observed_track(track, attenuated_fluorescence)`: vectorized port of `getObservedTrackGeom` + `fillObservedTrackLight` ([`fdsite.c`](trumpy/legacy/src/raytrace/fdsite.c)), computing solid-angle geometric factors $A \cos\theta / (4\pi r^2)$ and FOV culling ($\cos\theta > \cos 15^\circ$).
     - `do_ray_trace(cam_id, origins_site, rp_uv, n_pln, ages, molrads, rng)`: vectorized port of `doRayTrace` ([`doRayTrace.c`](trumpy/legacy/src/raytrace/doRayTrace.c)) and `trace` ([`trace.c`](trumpy/legacy/src/raytrace/trace.c)).
     - `get_accepted_track(track, observed_track, rng) -> PETimes`: vectorized port of `getAcceptedTrack` ([`acpttrack.c`](trumpy/legacy/src/raytrace/acpttrack.c)) including wavelength reduction factors, Poisson photon sampling, longitudinal segment spreading, tube live-flag filtering, saturation rate checks, and per-tube arrival time sorting.
     - `trace_photons` and `process_electronics`: connect `ObservedTrack` $\rightarrow$ `PETimes` $\rightarrow$ `TAFADCFrontEnd.digitize` for `Simulation.run()`.

3. **Camera, Optical, & Atmospheric Helpers ([`trumpy/optics.py`](trumpy/optics.py), [`trumpy/camera.py`](trumpy/camera.py), [`trumpy/shower.py`](trumpy/shower.py), [`trumpy/atmosphere.py`](trumpy/atmosphere.py))**
   - Added vectorized `snell_shift` and hexagonal PMT boundary detection `pmt_detect_hex` (from [`camera.c`](trumpy/legacy/src/raytrace/camera.c)) to [`trumpy/optics.py`](trumpy/optics.py).
   - Added focal-plane parameters and `CameraAssembly.default_ta_camera()` (256-PMT 16×16 hexagonal grid with Paraglas and BG3 `OpticalLayer`s) to [`trumpy/camera.py`](trumpy/camera.py).
   - Added vectorized `get_moliere_radius` and `get_nkg_dr` (from [`nkg.c`](trumpy/legacy/src/airshower/nkg.c)) to [`trumpy/shower.py`](trumpy/shower.py).
   - Initialized `rayleigh_ref_grammage = 2969.6` and `rayleigh_ref_wl = 400.0` (from [`scatter.c`](trumpy/legacy/src/airshower/scatter.c)) in `Atmosphere.__init__` ([`trumpy/atmosphere.py`](trumpy/atmosphere.py)).

4. **Unit Tests, Example Script, & Runtime Fine-Tuning ([`tests/test_telescope.py`](tests/test_telescope.py), [`example_run.py`](example_run.py))**
   - Added unit and integration tests in [`tests/test_telescope.py`](tests/test_telescope.py) and updated [`example_run.py`](example_run.py) to run with `FDSite`, `TelescopeGeometry`, `CameraAssembly`, and `Atmosphere` (archiving the previous dummy-experiment script as [`example_run_202610.py`](example_run_202610.py)).
   - **FADC readout window alignment:** Referenced the digitization time window in `FDSite.process_electronics` to `t_ref = pe_times.t1 - pre_trigger_ns` (matching `tref` in [`taelectronics.c`](trumpy/legacy/src/fadctel/taelectronics.c)) so photons arriving from distant showers ($R_p \sim 10\text{ km}$, time-of-flight $\sim 33\ \mu\text{s}$) land inside the 256-bin FADC readout window.
   - **Horizontal ray stability & Awkward v2 compatibility:** Guarded `dh == 0` denominators inside `np.where` in [`trumpy/atmosphere.py`](trumpy/atmosphere.py) to avoid divide-by-zero `RuntimeWarning`s on horizontal rays, and used `ak.to_numpy(...).shape` when inspecting Awkward v2 waveform arrays.

---

## 4. Priority 3 Implementation: Kakimoto Fluorescence, Ozone Absorption, & Cherenkov Light (November 26–28, 2026)

### Summary of Changes

1. **Kakimoto Fluorescence Yield & FLASH Spectrum ([`trumpy/fluorescence.py`](trumpy/fluorescence.py), [`tests/test_fluorescence.py`](tests/test_fluorescence.py))**
   - Replaced the dummy `5.0` yield in `KakimotoYield` with vectorized ports of `kakimotoFYByMeV`, the 21-line FLASH spectrum (`FLASH_SPECTRUM_LINES`), and `flashSpectrum` auto-binning from [`flash.c`](trumpy/legacy/src/airshower/flash.c), normalized over $[300, 400)\text{ nm}$ (`flash_normalization = 0.978887`).
   - Added `default_wavelength_bands()` for the legacy 50-band 5 nm grid (`252.5..497.5` nm) and broadband single-band fallback for 1-wavelength configurations.

2. **Vectorized Ozone Absorption ([`trumpy/atmosphere.py`](trumpy/atmosphere.py), [`tests/test_atmosphere.py`](tests/test_atmosphere.py))**
   - Ported `getOzoneAbsorbtionFraction` and the 40-level Dobson-unit ozone column depth table (`OZONE_COLUMN_DEPTH_DU`, 0–39 km) from [`scatter.c`](trumpy/legacy/src/airshower/scatter.c) as vectorized `Atmosphere.ozone_optical_depth` and `Atmosphere.get_ozone_absorption_fraction`.
   - Integrated `tau_ozone` directly into `Atmosphere.get_transmission()` alongside Rayleigh and Mie optical depths.

3. **Direct, Rayleigh-Scattered, & Mie-Scattered Cherenkov Light ([`trumpy/cherenkov.py`](trumpy/cherenkov.py), [`trumpy/atmosphere.py`](trumpy/atmosphere.py), [`trumpy/track.py`](trumpy/track.py), [`trumpy/telescope.py`](trumpy/telescope.py), [`trumpy/simulation.py`](trumpy/simulation.py), [`tests/test_cherenkov.py`](tests/test_cherenkov.py))**
   - Created [`trumpy/cherenkov.py`](trumpy/cherenkov.py) implementing `CherenkovModel` and vectorized `NerlingCherenkov` (air refractivity $\delta$, Cherenkov threshold energy, Nerling differential electron spectrum, 48-node Gauss-Legendre Cherenkov integral, Frank-Tamm `cv_spectrum`, `photon_increment_rate`, and `phase_function` supporting both `CVPHASE_TRADITIONAL` and Nerling Eq. 21).
   - Added vectorized Mie/Rayleigh phase functions (`mie_scatter_function`, `rayleigh_scatter_function`), segment scattering fractions (`get_mie_scatter_fraction`, `get_rayleigh_scatter_fraction`), and Cherenkov track propagation (`get_cherenkov_production`, `get_cherenkov_scatter_fractions`, `get_cherenkov_phase_functions`) to [`trumpy/atmosphere.py`](trumpy/atmosphere.py).
   - Added `Track.midpoints` to [`trumpy/track.py`](trumpy/track.py), populated `ObservedTrack.n_cv_dir`, `n_cv_mie`, and `n_cv_ray` in `FDSite.get_observed_track` ([`trumpy/telescope.py`](trumpy/telescope.py)), and wired Cherenkov production and midpoint transmission into `Simulation.run()` ([`trumpy/simulation.py`](trumpy/simulation.py)).

### Next Priority: Lightweight Track-Pixel Simulation
- *(Completed in Section 5 below.)*

---

## 5. Lightweight Mirror Optics, Linear-Pixel Projection, & Photon-Flux Triggers (December 21, 2026)

### Summary of Changes

1. **50-Band TA Optical Throughput Tables ([`trumpy/camera.py`](trumpy/camera.py))**
   - Ported legacy 50-band default optical curves (`DEFAULT_MIRROR_REFLECTIVITY_50`, `DEFAULT_PARAGLAS_TRANS_50`, `DEFAULT_BG3_TRANS_50`, `DEFAULT_PMT_MAX_QE`, `DEFAULT_PMT_REL_QE_50`) from [`mirref.h`](trumpy/legacy/inc/mirref.h), [`paraglas.h`](trumpy/legacy/inc/paraglas.h), [`bg3.h`](trumpy/legacy/inc/bg3.h), and [`pmt_qe.h`](trumpy/legacy/inc/pmt_qe.h).
   - Added `OpticalThroughput` (`net_efficiency`, `default_ta` with automatic wavelength interpolation and configurable `camera_shadow_fraction`, plus `flat`).

2. **Lightweight Site Geometry, Linear Pixels, & Triggers ([`trumpy/lightweight.py`](trumpy/lightweight.py))**
   - **`LightweightSiteGeometry`:** Supports both a single rectangular azimuth × elevation acceptance (`from_single_aperture`, up to $360^\circ$ azimuth, `use_cos_theta=False` default) and $M$ independent square-ish mirrors (`from_mirror_ring`, `use_cos_theta=True` default) where overlapping mirrors each receive full unsplit light.
   - **1D SDP Linear-Pixel Projection (`MirrorPixelTrack`, `LinearPixelResponse`):** Vectorized proportional angular-overlap projection of fluorescence and direct/Mie/Rayleigh Cherenkov PEs onto configurable-width pixels (`pixel_size_deg`, optional `randomize_pixel_phase`) with exact photon conservation and per-pixel arrival/dwell times.
   - **Pluggable Photon-Flux Triggers (`PixelTrigger`):** Implemented `SNRContiguousTrigger` (signal vs. NSB integrated over pixel dwell/gate time with optional Poisson fluctuations and `nsb_rate_from_sky_brightness` helper) and `PEThresholdTrigger`.
   - **`LightweightSite`:** Implements `Simulation`'s `Experiment` protocol directly without Monte Carlo ray tracing or FADC electronics modeling, keeping `FDSite` untouched.

3. **Tests & Example ([`tests/test_lightweight.py`](tests/test_lightweight.py), [`example_lightweight.py`](example_lightweight.py))**
   - Verified 50-band throughput, rectangular FOV bounds, exact photon conservation across `0.5°`, `1.0°`, and `2.0°` pixelizations, overlapping mirror doubling, both trigger models, and end-to-end 50-band `Simulation.run()` (all 6 test modules in `tests/` passing).

### Next Priority: Physical `AirShowerGenerator` Track Source
- *(Completed in Section 6 below.)*

---

## 6. Air Shower Monte Carlo Generator (`AirShowerGenerator`) (December 25, 2026)

### Summary of Changes

1. **Legacy Nerling Energy Deposition & Auger $(X_{\max}, L, R)$ Profile ([`trumpy/shower.py`](trumpy/shower.py))**
   - Ported `nerling_alpha_eff(age, dedx_model=1)` from [`nerling.c`](trumpy/legacy/src/airshower/nerling.c) (MeV/(g/cm²), supporting legacy `DEDX_MODEL` parameter sets 1–6 and 12–16) and added `shower_age`.
   - Extended `GaisserHillasProfile` with log-space evaluation, `L` and `R` properties, `evaluate_dedep_nerling`, two-panel 64-node Gauss-Legendre `calorimetric_energy_mev`, and `GaisserHillasProfile.from_auger_lr(...)` normalizing $N_{\max}$ to exact calorimetric energy $(1 - f_{\text{inv}}) E$.

2. **Inverse Grammage Lookup & Event Truth Metadata ([`trumpy/atmosphere.py`](trumpy/atmosphere.py), [`trumpy/track.py`](trumpy/track.py), [`trumpy/simulation.py`](trumpy/simulation.py))**
   - Added monotone `PchipInterpolator` inverse lookup `get_altitude_from_grammage` in $\ln(X)$ space on `AtmosphericProfile` and `Atmosphere`.
   - Added optional `xmax` and `profile` fields on `Track` and exported `zenith`, `impact_v`, `track_uv`, and `xmax` in triggered Awkward records from `Simulation.run()`.

3. **Air Shower MC Generator ([`trumpy/generator.py`](trumpy/generator.py), [`tests/test_generator.py`](tests/test_generator.py), [`example_lightweight.py`](example_lightweight.py))**
   - Implemented `CircleImpactRegion` and arbitrary simple `PolygonImpactRegion` (convex or concave, Shoelace area, vectorized ray-casting `contains`, batched rejection `sample`).
   - Implemented `FlatEarthGeometry` behind an extensible `EarthGeometry` protocol (`surface_point`, `local_to_clf_direction`, vectorized grammage-stepped `build_segment_geometry`) ready for a future `EllipsoidalEarthGeometry`.
   - Implemented `AugerLRProfileSampler` (flat $X_{\max}$, truncated-Gaussian $(L, R)$) behind a `ProfileSampler` protocol ready for a future shower-library reader.
   - Implemented `AirShowerGenerator` (`TrackSource`) with $\sin\theta \cos\theta$ isotropic flat-detector zenith sampling, monoenergetic / flat-$\log E$ / power-law energy sampling, and `thrown_solid_angle_sr` / `thrown_aperture_m2_sr` exposure properties.
   - Verified all 7 test modules in `tests/` and ran a 200-trial 50-band lightweight MC throw in [`example_lightweight.py`](example_lightweight.py) (~20 ms/trial).

### Next Potential Priorities
- Multi-site / stereo `Simulation` support, curved/ellipsoidal `EarthGeometry`, shower-library `ProfileSampler`, or Parquet/output export helpers for lightweight aperture studies.

