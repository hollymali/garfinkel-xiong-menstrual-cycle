"""Shared settings and FFT calculation for the two simple steepness sweeps."""

from pathlib import Path
import importlib.util
import json
import numpy as np

HERE = Path(__file__).resolve().parent
# Use the original sinusoidal solver for the FFT-only sweeps.
spec = importlib.util.spec_from_file_location("sinusoidal_model", HERE.parent / "meeting13" / "MODEL.py")
MODEL = importlib.util.module_from_spec(spec)
spec.loader.exec_module(MODEL)

STEP = 0.05
LH = np.round(np.arange(1, 5 + STEP / 2, STEP), 8)
DEFAULT_LH = MODEL.REFERENCE["inhibition_exponent"]
DEFAULT_N = MODEL.REFERENCE["n_amplitude_exponent"]
AMPLITUDE = np.unique(np.r_[LH, DEFAULT_N])  # Include the exact 2.36 baseline.
PERIODS = np.array([1., 2., 4., 8., 12., 24.])
FREQUENCY = np.fft.rfftfreq(618, d=7 / 60)
FFT_PERIODS = np.r_[np.inf, 1 / FREQUENCY[1:]]
BANDS = (FFT_PERIODS >= 0.95 * PERIODS[:, None]) & (FFT_PERIODS <= 1.05 * PERIODS[:, None])


def sample_pair(pair):
    """Simulate one (LH steepness, N-to-amplitude steepness) pair."""
    lh, amplitude = pair
    parameters = dict(MODEL.REFERENCE, inhibition_exponent=float(lh),
                      n_amplitude_exponent=float(amplitude))
    trace = MODEL.simulate_retained(parameters, warm=96., output=73.)
    # Start at 08:00, one hour after warmup. Keep every 280th 1.5-second step.
    samples = trace["E2"][2400::280][:618].copy()
    assert samples.shape == (618,) and np.isfinite(samples).all()
    return samples


def measure(samples):
    """Sum raw squared FFT magnitudes within +/-5% of each target period."""
    spectrum = np.abs(np.fft.rfft(samples, axis=-1)) ** 2
    power = np.stack([spectrum[..., band].sum(axis=-1) for band in BANDS], axis=-1)
    # For an even sample count, the Nyquist bin has only one frequency partner.
    oscillatory = spectrum[..., 1:-1].sum(axis=-1) + 0.5 * spectrum[..., -1]
    share = 100 * power[..., -1] / oscillatory
    assert np.isfinite(power).all() and np.all(power > 0)
    return power, share


def save(name, samples, power, baseline, **axes):
    np.savez_compressed(HERE / (name + ".npz"), **axes, e2_samples=samples,
                        power=power, fold=power / baseline, baseline_power=baseline,
                        periods_h=PERIODS, band_bin_counts=BANDS.sum(axis=1),
                        sample_minutes=7., fft_start_clock_h=8., warmup_h=96.,
                        baseline_parameters=json.dumps(MODEL.REFERENCE),
                        convention="raw |rFFT|^2; summed +/-5% period bands; no detrending or /N")


def table(name, coordinates, power, baseline, labels):
    rows = np.column_stack([*coordinates, power.reshape(-1, 6), (power / baseline).reshape(-1, 6)])
    header = labels + [f"raw_power_{p:g}h" for p in PERIODS] + [f"fold_{p:g}h" for p in PERIODS]
    np.savetxt(HERE / (name + ".csv"), rows, delimiter=",", comments="", header=",".join(header))
