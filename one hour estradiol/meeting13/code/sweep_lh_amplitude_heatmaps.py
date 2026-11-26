"""Sweep LH desensitization versus the independent N-to-pulse-amplitude exponent.

Run: python "meeting13/code/sweep_lh_amplitude_heatmaps.py"
Add --reuse to redraw saved simulations. Requires NumPy and Matplotlib.
Both steepnesses span 1-5 in 0.25 steps, including the exact default pair.
E2-to-N feedback and N-to-pulse-period exponents stay at 2.36.
Saves six-panel relative/raw heatmaps, raw samples/spectra, and a CSV table.
"""

from common_paths import DATA, CHECKS
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np

import MODEL as model
import scn_minimum_heatmap as scn
from plot_fft_heatmaps import plot_heatmaps

LH = np.linspace(1, 5, 17)
DEFAULT_N = float(model.REFERENCE["e2_feedback_exponent"])
DEFAULT_LH = float(model.REFERENCE["inhibition_exponent"])
AMPLITUDE = np.unique(np.r_[LH, DEFAULT_N])
HOURS = np.arange(0., 72., 7 / 60)
PERIODS_H = scn.PERIODS_H
DATA_FILE = DATA / "lh_amplitude_joint_heatmaps.npz"


def sample_pair(lh, amplitude):
    parameters = dict(model.REFERENCE, inhibition_exponent=float(lh),
                      n_amplitude_exponent=float(amplitude),
                      e2_feedback_exponent=DEFAULT_N, n_period_exponent=DEFAULT_N)
    trace = model.simulate_retained(parameters, warm=96., output=73.)
    samples = trace["E2"][2400::280][:len(HOURS)]
    np.testing.assert_allclose(trace["time_h"][2400::280][:len(HOURS)], 97 + HOURS,
                               rtol=0, atol=1e-10)
    if not np.isfinite(samples).all():
        raise ValueError("Expected finite seven-minute E2 samples.")
    return samples


def calculate():
    samples = np.empty((len(AMPLITUDE), len(LH), len(HOURS)))
    # A local temporary folder also works when the Windows helper cannot read
    # an application's private system-temp location. It is removed on exit.
    with tempfile.TemporaryDirectory(prefix=".tmp_lh_amplitude_", dir=CHECKS) as scratch:
        old_temp = tempfile.tempdir
        try:
            tempfile.tempdir = scratch
            model.cached_runner.cache_clear()
            for row, amplitude in enumerate(AMPLITUDE):
                for column, lh in enumerate(LH):
                    samples[row, column] = sample_pair(lh, amplitude)
                print(f"Completed amplitude row {row+1}/{len(AMPLITUDE)}", flush=True)
        finally:
            model.cached_runner.cache_clear()
            tempfile.tempdir = old_temp
    return dict(lh_steepness=LH, amplitude_exponent=AMPLITUDE, e2_samples=samples,
                periods_h=PERIODS_H, hours=HOURS, sample_minutes=7., sample_step_h=7/60,
                sample_count=len(HOURS), warmup_h=96., fft_start_clock_h=8,
                fixed_e2_feedback_exponent=DEFAULT_N, fixed_n_period_exponent=DEFAULT_N,
                baseline_parameters=json.dumps(model.REFERENCE),
                model_sha256=hashlib.sha256(Path(model.__file__).read_bytes()).hexdigest(),
                x_axis_values_key="lh_steepness", y_axis_values_key="amplitude_exponent",
                x_parameter="inhibition_exponent", y_parameter="n_amplitude_exponent",
                x_label="LH desensitization steepness", y_label="N→pulse amplitude exponent",
                plot_scope=f"E2→N feedback and N→pulse period exponents fixed at {DEFAULT_N:g}")


def load():
    with np.load(DATA_FILE, allow_pickle=False) as saved:
        data = dict(saved)
    np.testing.assert_array_equal(data["lh_steepness"], LH)
    np.testing.assert_array_equal(data["amplitude_exponent"], AMPLITUDE)
    if (str(data["model_sha256"]) != hashlib.sha256(Path(model.__file__).read_bytes()).hexdigest()
            or json.loads(str(data["baseline_parameters"])) != model.REFERENCE):
        raise ValueError("Model changed; rerun without --reuse.")
    return data


def analyze(data):
    samples = data["e2_samples"]
    if samples.shape != (len(AMPLITUDE), len(LH), len(HOURS)):
        raise ValueError("Unexpected saved sample shape.")
    bands = scn.sum_period_bands(dict(e2_samples=samples.reshape(-1, len(HOURS)),
                                     periods_h=PERIODS_H, sample_minutes=7.))
    power = bands["raw_power"].reshape(len(PERIODS_H), len(AMPLITUDE), len(LH))
    i, j = np.flatnonzero(AMPLITUDE == DEFAULT_N)[0], np.flatnonzero(LH == DEFAULT_LH)[0]
    baseline = power[:, i, j]
    if not np.isfinite(power).all() or np.any(power <= 0):
        raise ValueError("Band powers must be finite and positive.")
    ratio = power / baseline[:, None, None]
    coefficients = np.fft.rfft(samples, axis=-1)
    data.update(power=power, baseline_power=baseline, fold_change=ratio,
                baseline_xy=np.array([DEFAULT_LH, DEFAULT_N]),
                band_fraction=scn.BAND_TOLERANCE,
                band_half_width_h=PERIODS_H*scn.BAND_TOLERANCE,
                band_low_h=bands["band_lower_hours"], band_high_h=bands["band_upper_hours"],
                bin_counts=bands["band_bin_counts"], spectrum_power=np.abs(coefficients)**2,
                spectrum_frequency_cph=np.fft.rfftfreq(len(HOURS), d=7/60),
                convention="sum of raw |rFFT|^2; no mean subtraction; no /N or /N^2; +/-5% period windows",
                longer_preservation_tolerance=.20,
                longer_preserved=np.all(np.abs(ratio[2:]-1) <= .20+1e-12, axis=0))
    return data


def write_table(data):
    x, y = np.meshgrid(LH, AMPLITUDE)
    ratio = data["fold_change"]
    table = np.column_stack((x.ravel(), y.ravel(), data["power"].reshape(6, -1).T,
                             ratio.reshape(6, -1).T,
                             np.max(np.abs(ratio[2:]-1), axis=0).ravel(),
                             data["longer_preserved"].ravel()))
    header = ["lh_desensitization_steepness", "n_amplitude_exponent"]
    header += [f"raw_power_{p:g}h" for p in PERIODS_H] + [f"fold_{p:g}h" for p in PERIODS_H]
    header += ["max_longer_fractional_change", "all_longer_within20percent"]
    np.savetxt(DATA_FILE.with_suffix(".csv"), table, delimiter=",", comments="", header=",".join(header))
    for period, values in zip(PERIODS_H, ratio):
        print(f"{period:g} h: {values.min():.4g}-{values.max():.4g}x baseline", flush=True)
    print(f"Settings preserving all four longer bands within +/-20%: {data['longer_preserved'].sum()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse", action="store_true")
    args = parser.parse_args()
    data = load() if args.reuse else calculate()
    np.savez_compressed(DATA_FILE, **data)
    data = analyze(data)
    np.savez_compressed(DATA_FILE, **data)
    write_table(data)
    plot_heatmaps(DATA_FILE, show=False, relative=True)
    plot_heatmaps(DATA_FILE, show=False, relative=False)


if __name__ == "__main__":
    main()
