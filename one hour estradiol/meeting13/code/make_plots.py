"""Reproduce the five Meeting 13 figures shown in the meeting screenshots.

Run: python meeting13/code/make_plots.py
Redraw saved simulations without rerunning the model: add --reuse.
The joint/amplitude figures start at 08:00; LH/SCN figures start at 07:00.
All use the adjacent MODEL.py, 96 h warmup, and raw seven-minute samples.
"""

from common_paths import MEETING, DATA, FIGURES, CHECKS
import argparse
import hashlib
import json
from pathlib import Path
import sys

HERE = MEETING
sys.dont_write_bytecode = True

import numpy as np
from PIL import Image
import MODEL
import scn_sinusoid_comparison as sine
import scn_minimum_heatmap as scn
import steepness_one_at_a_time_heatmaps as single
import sweep_lh_amplitude_heatmaps as joint
from plot_fft_heatmaps import plot_heatmaps


def save_single(name, data):
    data = single.analyze(data)
    np.savez_compressed(DATA / f"{name}_rhythm_heatmap.npz", **data)
    single.write_table(name, data)
    figure = single.make_figure(name, data)
    figure.savefig(FIGURES / f"{name}_rhythm_heatmap.png", dpi=180, facecolor="white")
    single.plt.close(figure)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse", action="store_true")
    args = parser.parse_args()
    model_hash = hashlib.sha256(Path(MODEL.__file__).read_bytes()).hexdigest()

    data = joint.analyze(joint.load() if args.reuse else joint.calculate())
    np.savez_compressed(joint.DATA_FILE, **data)
    joint.write_table(data)
    plot_heatmaps(joint.DATA_FILE, show=False, relative=True)

    # The amplitude-only plot is the LH=5 slice of that SAME joint sweep.
    # Reusing it avoids a duplicate set of simulations and inconsistent defaults.
    column = np.flatnonzero(data["lh_steepness"] == joint.DEFAULT_LH).item()
    amplitude = save_single("n_amplitude", dict(
        parameter_key="n_amplitude_exponent", parameter_label="N→pulse amplitude exponent",
        parameter_values=data["amplitude_exponent"], baseline_value=joint.DEFAULT_N,
        scope_note="Pulse-period exponent and E2→N feedback exponent stay at 2.36.",
        e2_samples=data["e2_samples"][:, column], periods_h=joint.PERIODS_H,
        hours=joint.HOURS, sample_minutes=7., start_clock_hour=8,
        baseline_parameters=data["baseline_parameters"], model_sha256=model_hash))

    name = "lh_desensitization"
    if args.reuse:
        lh_data = single.load_sweep(name)
    else:
        lh_data = single.calculate_sweep(name, single.sample_model(dict(MODEL.REFERENCE)))
    lh_data = save_single(name, lh_data)

    scn_data = scn.sum_period_bands(scn.load_sweep() if args.reuse else scn.calculate_sweep())
    scn.write_table(scn_data)
    figure = scn.make_figure(scn_data)
    figure.savefig(scn.PNG_PATH, dpi=180, facecolor="white")
    single.plt.close(figure)

    # The three-day comparison uses the same raw SCN sweep samples.
    comparisons = {}
    gaps = {}
    for minimum in sine.SCN_MINIMA:
        row = np.flatnonzero(scn_data["scn_minima"] == minimum).item()
        hours, sampled = scn_data["hours"], scn_data["e2_samples"][row]
        fitted, median, mean = sine.fit_daily_sine(hours, sampled)
        comparisons[minimum] = (hours, sampled, fitted, median, mean)
        gaps[str(minimum)] = dict(median_absolute_gap=median, mean_absolute_gap=mean)
    figure = sine.create_figure(comparisons)
    figure.savefig(FIGURES / sine.OUTPUT_NAME, dpi=180, facecolor="white")
    single.plt.close(figure)

    names = ("lh_amplitude_joint_heatmaps_relative.png", "n_amplitude_rhythm_heatmap.png",
             "lh_desensitization_rhythm_heatmap.png", "scn_minimum_rhythm_heatmap.png",
             sine.OUTPUT_NAME)
    images = {}
    for name in names:
        path = FIGURES / name
        with Image.open(path) as image:
            image.verify()
        with Image.open(path) as image:
            images[name] = dict(width=image.width, height=image.height,
                                sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    assert all(len(case[0]) == 618 for case in comparisons.values())
    np.testing.assert_array_equal(scn_data["band_bin_counts"], [7, 3, 1, 1, 1, 1])
    np.testing.assert_array_equal(amplitude["band_bin_counts"], scn_data["band_bin_counts"])
    assert model_hash == hashlib.sha256(Path(MODEL.__file__).read_bytes()).hexdigest()
    report = dict(model_file="MODEL.py", model_sha256=model_hash,
                  parameters=MODEL.REFERENCE, sample_count=618, sample_minutes=7,
                  warmup_hours=96, band_fraction=.05, band_bin_counts=[7, 3, 1, 1, 1, 1],
                  start_clock_hour=dict(joint_and_amplitude=8, lh_and_scn=7),
                  scn_sine_residuals_pg_ml=gaps, figures=images,
                  joint_shape=list(data["power"].shape),
                  cache_reuse=args.reuse)
    (CHECKS / "plot_verification.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("Five figures saved and verified in " + str(HERE), flush=True)
    for name in names:
        print(name, flush=True)


if __name__ == "__main__":
    main()
