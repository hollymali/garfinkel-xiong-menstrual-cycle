"""Sweep independent N-to-pulse amplitude and period exponents, each from 1-5.

Run: python "meeting13/code/pulse_steepness_heatmaps.py"
Redraw saved samples: add --reuse. Requires NumPy and Matplotlib.
Add --fine to check 2.16-2.56 in 0.05 steps around the default 2.36.
E2-to-N feedback, LH desensitization, and all other
parameters remain at defaults. Uses the joint plots' 08:00 sampling window.
Saves six joint heatmaps, two one-at-a-time figures, and selectivity tables.
"""

from common_paths import MEETING, DATA, FIGURES
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import steepness_one_at_a_time_heatmaps as oat
from plot_fft_heatmaps import plot_heatmaps

HERE = MEETING
MODEL = oat.model
DEFAULT = float(MODEL.REFERENCE["n_amplitude_exponent"])
AMPLITUDE = np.unique(np.r_[np.linspace(1, 5, 17), DEFAULT])
PERIOD = AMPLITUDE.copy()
PERIODS_H = oat.PERIODS_H
HOURS = oat.HOURS
DATA_FILE = DATA / "pulse_steepness_joint_heatmaps.npz"
LONG_TOLERANCE = .20


def sample_pair(amplitude, period):
    parameters = dict(MODEL.REFERENCE, e2_feedback_exponent=DEFAULT,
                      n_amplitude_exponent=float(amplitude), n_period_exponent=float(period))
    trace = MODEL.simulate_retained(parameters, warm=96., output=73.)
    values = trace["E2"][2400::280][:len(HOURS)]
    if values.shape != HOURS.shape or not np.isfinite(values).all():
        raise ValueError("Expected 618 finite seven-minute samples from 08:00.")
    return values


def calculate():
    samples = np.empty((len(PERIOD), len(AMPLITUDE), len(HOURS)))
    for row, period in enumerate(PERIOD):
        for column, amplitude in enumerate(AMPLITUDE):
            samples[row, column] = sample_pair(amplitude, period)
        print(f"Completed independent-period row {row+1}/{len(PERIOD)}", flush=True)
    return dict(amplitude_exponent=AMPLITUDE, period_exponent=PERIOD, e2_samples=samples,
                periods_h=PERIODS_H, hours=HOURS, sample_minutes=7., sample_count=len(HOURS),
                sample_step_h=7/60, warmup_h=96., fft_start_clock_h=8,
                fixed_e2_feedback_exponent=DEFAULT,
                baseline_parameters=json.dumps(MODEL.REFERENCE),
                model_sha256=hashlib.sha256(Path(MODEL.__file__).read_bytes()).hexdigest(),
                x_axis_values_key="amplitude_exponent", y_axis_values_key="period_exponent",
                x_label="N→pulse amplitude exponent", y_label="N→pulse period exponent",
                x_parameter="n_amplitude_exponent", y_parameter="n_period_exponent",
                plot_scope=f"independent pulse exponents; E2→N feedback fixed at {DEFAULT:g}")


def load():
    with np.load(DATA_FILE, allow_pickle=False) as saved:
        data = {key: saved[key] for key in saved.files}
    np.testing.assert_array_equal(data["amplitude_exponent"], AMPLITUDE)
    np.testing.assert_array_equal(data["period_exponent"], PERIOD)
    if str(data["model_sha256"]) != hashlib.sha256(Path(MODEL.__file__).read_bytes()).hexdigest():
        raise ValueError("Model changed. Rerun without --reuse.")
    if json.loads(str(data["baseline_parameters"])) != MODEL.REFERENCE:
        raise ValueError("Model defaults changed. Rerun without --reuse.")
    return data


def analyze(data):
    samples = data["e2_samples"]
    bands = oat.scn.sum_period_bands(dict(e2_samples=samples.reshape(-1, len(HOURS)),
                                         periods_h=PERIODS_H, sample_minutes=7.))
    shape = (len(PERIODS_H), len(PERIOD), len(AMPLITUDE))
    power = bands["raw_power"].reshape(shape)
    i, j = np.flatnonzero(PERIOD == DEFAULT)[0], np.flatnonzero(AMPLITUDE == DEFAULT)[0]
    baseline = power[:, i, j]
    if not np.isfinite(power).all() or np.any(power <= 0):
        raise ValueError("Band powers must be finite and positive.")
    coefficients = np.fft.rfft(samples, axis=-1)
    data.update(power=power, baseline_power=baseline, fold_change=power/baseline[:, None, None],
                baseline_xy=np.array([DEFAULT, DEFAULT]), band_fraction=oat.scn.BAND_TOLERANCE,
                band_half_width_h=PERIODS_H*oat.scn.BAND_TOLERANCE,
                band_low_h=bands["band_lower_hours"], band_high_h=bands["band_upper_hours"],
                bin_counts=bands["band_bin_counts"],
                shares_of_total_oscillatory_power=bands["shares_of_total_oscillatory_power"].reshape(shape),
                spectrum_power=np.abs(coefficients)**2,
                spectrum_frequency_cph=np.fft.rfftfreq(len(HOURS), d=7/60),
                convention="sum of raw |rFFT|^2; no mean subtraction; no /N or /N^2; +/-5% period windows")
    data["longer_preservation_tolerance"] = LONG_TOLERANCE
    data["longer_preserved"] = np.all(np.abs(data["fold_change"][2:]-1) <= LONG_TOLERANCE+1e-12, axis=0)
    return data


def write_tables(data):
    tag = DATA_FILE.stem.removesuffix("_joint_heatmaps")
    x, y = np.meshgrid(AMPLITUDE, PERIOD)
    ratio = data["fold_change"]
    longest_change = np.max(np.abs(ratio[2:] - 1), axis=0)
    magnitude = np.maximum(ratio[:2], 1/ratio[:2])
    short_outside_tolerance = np.abs(ratio[:2] - 1) > LONG_TOLERANCE + 1e-12
    both_short_change = magnitude.min(axis=0)
    table = np.column_stack((x.ravel(), y.ravel(), data["power"].reshape(6, -1).T,
                             ratio.reshape(6, -1).T, longest_change.ravel(), both_short_change.ravel()))
    header = ["amplitude_exponent", "period_exponent"]
    header += [f"raw_power_{p:g}h" for p in PERIODS_H] + [f"fold_{p:g}h" for p in PERIODS_H]
    header += ["max_longer_fractional_change", "smaller_of_two_short_fold_changes"]
    np.savetxt(DATA_FILE.with_suffix(".csv"), table, delimiter=",", header=",".join(header), comments="")
    eligible = longest_change <= LONG_TOLERANCE + 1e-12
    selected = table[eligible.ravel()]
    selected = selected[np.argsort(-selected[:, -1])]
    np.savetxt(DATA / f"{tag}_selective_candidates.csv", selected, delimiter=",",
               header=",".join(header), comments="")
    i, j = np.flatnonzero(PERIOD == DEFAULT)[0], np.flatnonzero(AMPLITUDE == DEFAULT)[0]
    masks = {"joint": np.ones_like(eligible), "amplitude_only": np.indices(eligible.shape)[0] == i,
             "period_only": np.indices(eligible.shape)[1] == j}
    summary = []
    for name, mask in masks.items():
        good = eligible & mask
        indices = np.flatnonzero(good)
        best = indices[np.argmax(both_short_change.ravel()[indices])]
        row = table[best]
        count_both = int(np.sum(good & (both_short_change >= 2)))
        count_either = int(np.sum(good & (magnitude.max(axis=0) >= 2)))
        count_both20 = int(np.sum(good & short_outside_tolerance.all(axis=0)))
        count_either20 = int(np.sum(good & short_outside_tolerance.any(axis=0)))
        summary.append([name, int(good.sum()), count_both20, count_either20,
                        count_both, count_either, row[0], row[1], *row[8:14], row[-2]])
        print(f"{name}: {good.sum()} settings preserve 4/8/12/24 h within +/-20%; "
              f"{count_both} also change BOTH 1/2 h by at least twofold; "
              f"{count_either} change at least one short band twofold.", flush=True)
        print(f"Short bands outside the same 20% tolerance: both={count_both20}, either={count_either20}.", flush=True)
        print(f"Best simultaneous short-band change: amplitude={row[0]:g}, period={row[1]:g}; "
              f"1 h={row[8]:.4g}x, 2 h={row[9]:.4g}x; longer max change={100*row[-2]:.2f}%", flush=True)
    with (DATA / f"{tag}_selectivity_summary.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["sweep", "longer_preserved_count", "both_short_more_than20percent_count",
                         "either_short_more_than20percent_count", "both_short_twofold_count", "either_short_twofold_count",
                         "best_amplitude_exponent", "best_period_exponent",
                         *[f"fold_{p:g}h" for p in PERIODS_H], "max_longer_fractional_change"])
        writer.writerows(summary)


def make_one_at_a_time(data):
    i, j = np.flatnonzero(PERIOD == DEFAULT)[0], np.flatnonzero(AMPLITUDE == DEFAULT)[0]
    cases = (("n_amplitude", "n_amplitude_exponent", "N→pulse amplitude exponent", AMPLITUDE,
              data["e2_samples"][i], "Pulse-period exponent and E2→N feedback exponent stay at 2.36."),
             ("n_period", "n_period_exponent", "N→pulse period exponent", PERIOD,
              data["e2_samples"][:, j], "Pulse-amplitude exponent and E2→N feedback exponent stay at 2.36."))
    for name, key, label, values, samples, scope in cases:
        single = dict(parameter_key=key, parameter_label=label, parameter_values=values,
                      baseline_value=DEFAULT, scope_note=scope, e2_samples=samples,
                      periods_h=PERIODS_H, sample_minutes=7., start_clock_hour=8,
                      baseline_parameters=data["baseline_parameters"], model_sha256=data["model_sha256"])
        single = oat.analyze(single)
        np.savez_compressed(DATA / f"{name}_rhythm_heatmap.npz", **single)
        oat.write_table(name, single)
        fig = oat.make_figure(name, single)
        fig.savefig(FIGURES / f"{name}_rhythm_heatmap.png", dpi=180, facecolor="white")
        oat.plt.close(fig)


def main():
    global AMPLITUDE, PERIOD, DATA_FILE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse", action="store_true")
    parser.add_argument("--fine", action="store_true")
    args = parser.parse_args()
    if args.fine:
        AMPLITUDE = DEFAULT + np.arange(-4, 5)*.05
        PERIOD = AMPLITUDE.copy()
        DATA_FILE = DATA / "pulse_steepness_fine_joint_heatmaps.npz"
    data = load() if args.reuse else calculate()
    np.savez_compressed(DATA_FILE, **data)  # Retain expensive raw simulations before plotting.
    data = analyze(data)
    np.savez_compressed(DATA_FILE, **data)
    write_tables(data)
    plot_heatmaps(DATA_FILE, show=False, relative=True)
    plot_heatmaps(DATA_FILE, show=False, relative=False)
    if not args.fine:
        make_one_at_a_time(data)
    print(f"Saved independent pulse-exponent outputs in {HERE}", flush=True)


if __name__ == "__main__":
    main()
