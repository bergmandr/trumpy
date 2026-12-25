import inspect
import numpy as np
import awkward as ak
from typing import Protocol, Iterator, Tuple

# We import the Track dataclass we made earlier
from trumpy.track import Track

# --- Protocols defining the expected interfaces ---

class TrackSource(Protocol):
    def generate_event(self, rng: np.random.Generator, timestamp: float)->Track: ...

class RunSchedule(Protocol):
    def get_trials(self)->Iterator[Tuple[int, float]]:
        """Yields (trial_id, timestamp_seconds) until the run is complete."""
        ...

class AtmosphereModel(Protocol):
    def get_temperature(self, altitudes: np.ndarray)->np.ndarray: ...
    def get_pressure(self, altitudes: np.ndarray)-> np.ndarray: ...
    def get_density(self, altitudes: np.ndarray)->np.ndarray: ...
    def get_grammage(self, altitudes: np.ndarray)->np.ndarray: ...
    def get_slant_depth(self, altitudes: np.ndarray, zenith_angle: float)->np.ndarray: ...
    def get_fluorescence_yield(self, altitudes: np.ndarray, dedep: np.ndarray, wavelengths: np.ndarray)->np.ndarray: ...
    def get_transmission(self, emission_points: np.ndarray, mirror_centers: np.ndarray, wavelengths: np.ndarray)->np.ndarray: ...

class Experiment(Protocol):
    wavelength_bands: np.ndarray
    mirror_centers: np.ndarray
    def passes_fast_cuts(self, track: Track)->bool:
        """Evaluates EvsRp and FOV cuts to quickly discard doomed tracks."""
        ...
    def trace_photons(self, track: Track, photons_at_mirrors: np.ndarray, rng: np.random.Generator)->ak.Array:
        """Returns jagged PE arrival times grouped by PMT."""
        ...
    def process_electronics(self, pe_times: ak.Array, rng: np.random.Generator)->ak.Array:
        """Digitizes waveforms and evaluates the hardware trigger."""
        ...

# --- The Main Orchestrator ---

class Simulation:
    """Orchestrates the Monte Carlo execution pipeline."""
    
    def __init__(
        self,
        experiment: Experiment,
        atmosphere: AtmosphereModel,
        source: TrackSource,
        schedule: RunSchedule,
        seed: int = 42
    ):
        self.experiment = experiment
        self.atmosphere = atmosphere
        self.source = source
        self.schedule = schedule
        
        # Initialize the global random number generator for this run
        self.rng = np.random.default_rng(seed)

        # Check once whether experiment.trace_photons accepts transmission/atmosphere for Cherenkov
        trace_params = inspect.signature(self.experiment.trace_photons).parameters
        self._trace_accepts_cherenkov = (
            "transmission" in trace_params and "atmosphere" in trace_params
        )
        self._atmos_supports_cherenkov = hasattr(
            self.atmosphere, "get_cherenkov_production"
        )

    def run(self)->ak.Array:
        """
        Executes the main event loop and returns an Awkward record array of triggered events.
        """
        triggered_events = []

        for trial_id, timestamp in self.schedule.get_trials():
            
            # 1. Generate the physical track
            track = self.source.generate_event(self.rng, timestamp)

            # 2. Fast geometric filters (e.g., E vs Rp cuts)
            if not self.experiment.passes_fast_cuts(track):
                continue

            wl = self.experiment.wavelength_bands

            # 3. Light Emission (Fluorescence & Cherenkov)
            # Yield shape: (nseg, n_wavelengths)
            photon_production = self.atmosphere.get_fluorescence_yield(
                track.altitude, track.dedep, wl
            )
            track.nfl = photon_production

            if self._atmos_supports_cherenkov:
                track.pcv, track.ncv = self.atmosphere.get_cherenkov_production(
                    track.positions,
                    track.track_uv,
                    track.dlseg,
                    track.dlmid,
                    track.dxseg,
                    track.age,
                    track.nch,
                    wl,
                )

            # 4. Atmospheric Transmission (from segment midpoints to mirrors)
            # Transmission shape: (nseg, n_mirrors, n_wavelengths)
            transmission = self.atmosphere.get_transmission(
                track.midpoints, self.experiment.mirror_centers, wl
            )
            
            # Broadcast to find actual fluorescence photons reaching the apertures
            photons_at_mirrors = photon_production[:, np.newaxis, :] * transmission

            # 5. Ray Tracing (Optics)
            # pe_times is a jagged Awkward array grouped by PMT ID
            if self._trace_accepts_cherenkov and self._atmos_supports_cherenkov:
                pe_times = self.experiment.trace_photons(
                    track,
                    photons_at_mirrors,
                    self.rng,
                    transmission=transmission,
                    atmosphere=self.atmosphere,
                )
            else:
                pe_times = self.experiment.trace_photons(
                    track, photons_at_mirrors, self.rng
                )

            # 6. Electronics & Trigger
            # Applies analog shaping, PMT gains, noise, FADC sampling, and evaluates trigger
            readout, is_triggered = self.experiment.process_electronics(pe_times, self.rng)

            # 7. Data Collection
            if is_triggered:
                xmax_val = track.xmax
                if xmax_val is None and track.profile is not None and hasattr(track.profile, "xmax"):
                    xmax_val = float(track.profile.xmax)
                # We package the event into a dictionary that maps perfectly to Awkward records
                event_data = {
                    "trial_id": trial_id,
                    "timestamp": timestamp,
                    "primary_species": track.species,
                    "log_e": track.log_e,
                    "zenith": float(track.zenith),
                    "impact_v": np.asarray(track.impact_v, dtype=np.float64).tolist(),
                    "track_uv": np.asarray(track.track_uv, dtype=np.float64).tolist(),
                    "xmax": float(xmax_val) if xmax_val is not None else float("nan"),
                    "readout": readout  # Contains pmt_ids/waveforms or lightweight pixel records
                }
                triggered_events.append(event_data)

        # Convert the list of dicts into a unified Awkward array
        if not triggered_events:
            print("Run completed: 0 triggered events.")
            return ak.Array([])
            
        print(f"Run completed: {len(triggered_events)} triggered events.")
        return ak.from_iter(triggered_events)