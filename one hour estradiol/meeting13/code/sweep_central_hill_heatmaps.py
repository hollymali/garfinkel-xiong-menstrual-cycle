"""Sweep LH desensitization versus the three central Hill exponents together.

Run: python "meeting13/code/sweep_central_hill_heatmaps.py"
Add --no-show to save the results without opening a window.
Add --raw for absolute power instead of the default baseline-relative view.
Requires numpy and matplotlib. Edit the two arrays below to change the grid.
"""

from common_paths import DATA
import argparse
import json
import hashlib
from pathlib import Path

import numpy as np

# Reuse the adjacent model and the explorer's FFT convention.
import MODEL
from parameter_sweep import FFT_HOURS, FFT_STEP_H, fft_spectrum

DATA_FILE = DATA / "central_hill_joint_heatmaps.npz"
LH_STEEPNESS = np.linspace(1, 5, 9)
CENTRAL_STEEPNESS = np.unique(np.r_[np.linspace(1, 5, 17), MODEL.REFERENCE["e2_feedback_exponent"]])
PERIODS_H = np.array([1., 2., 4., 8., 12., 24.])
BAND_FRACTION = 0.05
BAND_HALF_WIDTH_H = PERIODS_H * BAND_FRACTION


def sum_band_power(period, power):
    """Sum raw FFT powers whose period centers fall inside each closed band."""
    keep = ((period[:, None] >= PERIODS_H - BAND_HALF_WIDTH_H) &
            (period[:, None] <= PERIODS_H + BAND_HALF_WIDTH_H))
    counts = keep.sum(axis=0)
    if np.any(counts == 0):
        raise ValueError("A period window contains no FFT bins; use a longer trace.")
    return (power[:, None] * keep).sum(axis=0), counts


def measure_power(lh_steepness, central_steepness, full_spectrum=False):
    """Shared n changes E2 feedback and BOTH N pulse maps, as in the earlier shared-n experiment."""
    parameters = dict(MODEL.REFERENCE, inhibition_exponent=lh_steepness,
                      e2_feedback_exponent=central_steepness,
                      n_period_exponent=central_steepness,
                      n_amplitude_exponent=central_steepness)
    # 96 h warmup, then 73 h retained to cover 72 h starting at 08:00.
    trace = MODEL.simulate_retained(parameters, output=73.)
    samples = trace["E2"][2400::280][:len(FFT_HOURS)]
    if len(samples) != len(FFT_HOURS) or not np.isfinite(samples).all():
        raise ValueError("The simulation did not supply a complete finite FFT trace.")
    # Raw 7-minute samples: |rFFT|^2; no mean subtraction or division by N.
    period, power = fft_spectrum(samples)
    if full_spectrum:
        return power
    return sum_band_power(period, power)


def run_sweep():
    # All six powers at each parameter pair come from that pair's simulation.
    spectrum_periods = 1 / np.fft.rfftfreq(len(FFT_HOURS), d=FFT_STEP_H)[1:-1]
    spectra = np.empty((len(CENTRAL_STEEPNESS), len(LH_STEEPNESS), len(spectrum_periods)))
    powers = np.empty((len(PERIODS_H), len(CENTRAL_STEEPNESS), len(LH_STEEPNESS)))
    for row, central in enumerate(CENTRAL_STEEPNESS):
        for column, inhibition in enumerate(LH_STEEPNESS):
            spectra[row, column] = measure_power(inhibition, central, full_spectrum=True)
            powers[:, row, column], bin_counts = sum_band_power(spectrum_periods, spectra[row, column])
        print(f"Completed shared-n row {row + 1}/{len(CENTRAL_STEEPNESS)}", flush=True)

    baseline_xy = np.array([MODEL.REFERENCE["inhibition_exponent"],
                            MODEL.REFERENCE["e2_feedback_exponent"]])
    baseline_spectrum = measure_power(*baseline_xy, full_spectrum=True)
    baseline_power, _ = sum_band_power(spectrum_periods, baseline_spectrum)
    np.savez_compressed(DATA_FILE, lh_steepness=LH_STEEPNESS,
                        central_hill_exponent=CENTRAL_STEEPNESS, periods_h=PERIODS_H,
                        x_parameter="inhibition_exponent", y_parameter="central_hill_exponent",
                        scope="Shared n: E2-to-N feedback plus N-to-pulse timing and amplitude",
                        model_sha256=hashlib.sha256(Path(MODEL.__file__).read_bytes()).hexdigest(),
                        band_half_width_h=BAND_HALF_WIDTH_H,
                        band_fraction=BAND_FRACTION,
                        band_low_h=PERIODS_H-BAND_HALF_WIDTH_H,
                        band_high_h=PERIODS_H+BAND_HALF_WIDTH_H,
                        bin_counts=bin_counts, power=powers,
                        spectrum_periods_h=spectrum_periods, spectrum_power=spectra,
                        baseline_spectrum_power=baseline_spectrum,
                        baseline_xy=baseline_xy, baseline_power=baseline_power,
                        baseline_parameters=json.dumps(MODEL.REFERENCE),
                        sample_step_h=FFT_STEP_H, sample_count=len(FFT_HOURS),
                        warmup_h=MODEL.WARMUP_H, fft_start_clock_h=8,
                        convention=f"sum of raw |rFFT|^2; no mean subtraction; no /N or /N^2; period bands +/-{100*BAND_FRACTION:g}% of each target")
    # A readable table makes all measured powers available outside Python.
    x, y = np.meshgrid(LH_STEEPNESS, CENTRAL_STEEPNESS)
    table = np.column_stack((x.ravel(), y.ravel(), powers.reshape(len(PERIODS_H), -1).T))
    np.savetxt(DATA_FILE.with_suffix(".csv"), table, delimiter=",", comments="",
               header="LH_desensitization_steepness,shared_central_hill_exponent," +
                      ",".join(f"power_{period:g}h" for period in PERIODS_H))
    for target, count, values, baseline in zip(PERIODS_H, bin_counts, powers, baseline_power):
        print(f"{target:g} h +/-{100*BAND_FRACTION:g}% ({count} bins): power {values.min():.6g} to "
              f"{values.max():.6g}; baseline {baseline:.6g}")
    print(f"Saved {DATA_FILE} and {DATA_FILE.with_suffix('.csv')}")
    return DATA_FILE


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-show", action="store_true")
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    from plot_fft_heatmaps import plot_heatmaps
    plot_heatmaps(run_sweep(), show=not args.no_show, relative=not args.raw)
