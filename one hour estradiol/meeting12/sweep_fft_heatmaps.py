"""Sweep the existing HPG model and plot E2 FFT power at 1, 2, 4, 8, 12 and 24 h.

Run: python meeting12/sweep_fft_heatmaps.py
Add --no-show to save the results without opening a window.
Add --relative for the shared scale relative to default model power.
Requires numpy and matplotlib. Edit the two arrays below to change the grid.
"""
import argparse
import json
from pathlib import Path

import numpy as np

import sweep_model as MODEL
from parameter_sweep import FFT_HOURS, FFT_STEP_H, fft_spectrum

HERE = Path(__file__).resolve().parent
DATA_FILE = HERE / "fft_heatmaps.npz"
LH_STEEPNESS = np.linspace(1, 5, 9)
E2_N_STEEPNESS = np.linspace(1, 5, 17)
PERIODS_H = np.array([1., 2., 4., 8., 12., 24.])


def measure_power(lh_steepness, e2_n_steepness):
    """Use only E2 -> N feedback for Y; keep both N pulse maps at baseline."""
    parameters = dict(MODEL.REFERENCE, inhibition_exponent=lh_steepness,
                      e2_feedback_exponent=e2_n_steepness)
    # 96 h warmup, then 73 h retained to cover 72 h starting at 08:00.
    trace = MODEL.simulate_retained(parameters, output=73.)
    samples = trace["E2"][2400::280][:len(FFT_HOURS)]
    if len(samples) != len(FFT_HOURS) or not np.isfinite(samples).all():
        raise ValueError("The simulation did not supply a complete finite FFT trace.")
    # Raw 7-minute samples: |rFFT|^2; no mean subtraction or division by N.
    period, power = fft_spectrum(samples)
    bins = np.abs(1 / period[:, None] - 1 / PERIODS_H).argmin(axis=0)
    return power[bins], period[bins]


def run_sweep():
    # All six powers at each parameter pair come from that pair's simulation.
    powers = np.empty((len(PERIODS_H), len(E2_N_STEEPNESS), len(LH_STEEPNESS)))
    for row, feedback in enumerate(E2_N_STEEPNESS):
        for column, inhibition in enumerate(LH_STEEPNESS):
            powers[:, row, column], actual_periods = measure_power(inhibition, feedback)
        print(f"Completed feedback row {row + 1}/{len(E2_N_STEEPNESS)}", flush=True)

    baseline_xy = np.array([MODEL.REFERENCE["inhibition_exponent"],
                            MODEL.REFERENCE["central_hill_exponent"]])
    baseline_power, _ = measure_power(*baseline_xy)
    np.savez_compressed(DATA_FILE, lh_steepness=LH_STEEPNESS,
                        e2_n_steepness=E2_N_STEEPNESS, periods_h=PERIODS_H,
                        actual_periods_h=actual_periods, power=powers,
                        baseline_xy=baseline_xy, baseline_power=baseline_power,
                        baseline_parameters=json.dumps(MODEL.REFERENCE),
                        sample_step_h=FFT_STEP_H, sample_count=len(FFT_HOURS),
                        warmup_h=MODEL.WARMUP_H, fft_start_clock_h=8,
                        convention="raw |rFFT|^2; no mean subtraction; no /N or /N^2; nearest frequency bin")
    # A readable table makes all measured powers available outside Python.
    x, y = np.meshgrid(LH_STEEPNESS, E2_N_STEEPNESS)
    table = np.column_stack((x.ravel(), y.ravel(), powers.reshape(len(PERIODS_H), -1).T))
    np.savetxt(DATA_FILE.with_suffix(".csv"), table, delimiter=",", comments="",
               header="LH_desensitization_steepness,E2_to_N_steepness," +
                      ",".join(f"power_{period:g}h" for period in PERIODS_H))
    for target, actual, values, baseline in zip(PERIODS_H, actual_periods, powers, baseline_power):
        print(f"{target:g} h (FFT bin {actual:.6g} h): power {values.min():.6g} to "
              f"{values.max():.6g}; baseline {baseline:.6g}")
    print(f"Saved {DATA_FILE} and {DATA_FILE.with_suffix('.csv')}")
    return DATA_FILE


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-show", action="store_true")
    parser.add_argument("--relative", action="store_true")
    args = parser.parse_args()
    from plot_fft_heatmaps import plot_heatmaps
    plot_heatmaps(run_sweep(), show=not args.no_show, relative=args.relative)
