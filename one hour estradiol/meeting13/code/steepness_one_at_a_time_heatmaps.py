"""SCN-style E2 rhythm heatmaps for LH, shared central n, and E2-only sweeps.

Run: python "meeting13/code/steepness_one_at_a_time_heatmaps.py"
Add --reuse to redraw saved simulations; --raw saves absolute-power views.
Use --parameter central_hill to run only the historical shared-n experiment.
Sweep 1-5 in 0.2 steps, also including each exact default (LH 5; E2->N 2.36).
Only one model parameter changes per simulation. The shared-central experiment changes
E2 feedback plus both N pulse maps together; the GUI controls them independently. The
separate e2_feedback sweep isolates only E2->N while fixing both N pulse maps.
Matches the SCN figure: 96 h warmup, 72 h from 07:00, raw 7-minute samples,
direct |rFFT|^2 without mean subtraction or /N, and summed +/-5% period bands.
"""

from common_paths import DATA, FIGURES
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
from matplotlib.ticker import PercentFormatter
import numpy as np

import MODEL as model
import scn_minimum_heatmap as scn

GRID = np.linspace(1, 5, 21)
PERIODS_H = scn.PERIODS_H
HOURS = np.arange(0., 72., 7 / 60)
SPECS = {
    "lh_desensitization": ("inhibition_exponent", "LH desensitization steepness", float(model.REFERENCE["inhibition_exponent"])),
    "central_hill": ("central_hill_exponent", "shared central Hill exponent n", float(model.REFERENCE["e2_feedback_exponent"])),
    "e2_feedback": ("e2_feedback_exponent", "E2→N feedback steepness (only)", float(model.REFERENCE["e2_feedback_exponent"])),
}


def sample_model(parameters):
    """Use the existing parameterized solver and the SCN figure's 07:00 window."""
    trace = model.simulate_retained(parameters, warm=96., output=72.)
    samples = trace["E2"][::280][:len(HOURS)]
    if samples.shape != HOURS.shape or not np.isfinite(samples).all():
        raise ValueError("Expected 618 finite, unsmoothed seven-minute samples.")
    np.testing.assert_allclose(trace["time_h"][::280][:len(HOURS)], 96 + HOURS,
                               rtol=0, atol=1e-10)
    return samples


def calculate_sweep(name, baseline_samples):
    key, _, default = SPECS[name]
    values = np.unique(np.r_[GRID, default])
    samples = []
    for i, value in enumerate(values):
        overrides = (dict.fromkeys(("e2_feedback_exponent", "n_period_exponent",
                                     "n_amplitude_exponent"), float(value))
                     if key == "central_hill_exponent" else {key: float(value)})
        parameters = dict(model.REFERENCE, **overrides)
        samples.append(baseline_samples.copy() if value == default else sample_model(parameters))
        print(f"{name}: {i+1}/{len(values)}, steepness {value:g}", flush=True)
    return dict(parameter_key=key, parameter_values=values, baseline_value=default,
                periods_h=PERIODS_H, e2_samples=np.array(samples), hours=HOURS,
                sample_minutes=7., warmup_hours=96., start_clock_hour=7,
                baseline_parameters=json.dumps(model.REFERENCE),
                model_sha256=hashlib.sha256(Path(model.__file__).read_bytes()).hexdigest())


def load_sweep(name):
    with np.load(DATA / f"{name}_rhythm_heatmap.npz", allow_pickle=False) as saved:
        data = {key: saved[key] for key in saved.files}
    key, _, default = SPECS[name]
    np.testing.assert_array_equal(data["parameter_values"], np.unique(np.r_[GRID, default]))
    np.testing.assert_array_equal(data["periods_h"], PERIODS_H)
    if str(data["parameter_key"]) != key or float(data["baseline_value"]) != default:
        raise ValueError("Saved sweep settings differ; rerun without --reuse.")
    if str(data["model_sha256"]) != hashlib.sha256(Path(model.__file__).read_bytes()).hexdigest():
        raise ValueError("Model changed; rerun without --reuse.")
    if json.loads(str(data["baseline_parameters"])) != model.REFERENCE:
        raise ValueError("Model defaults changed; rerun without --reuse.")
    if data["e2_samples"].shape != (len(data["parameter_values"]), len(HOURS)):
        raise ValueError("Unexpected saved sample shape.")
    return data


def analyze(data):
    # Reuse exactly the SCN figure's raw band sums and oscillatory power shares.
    data = scn.sum_period_bands(data)
    columns = np.flatnonzero(data["parameter_values"] == data["baseline_value"])
    if len(columns) != 1:
        raise ValueError("The sweep must include its exact default once.")
    baseline = data["raw_power"][:, columns[0]]
    if np.any(baseline <= 0) or not np.isfinite(baseline).all():
        raise ValueError("Every baseline band must have finite positive power.")
    data["baseline_band_power"] = baseline
    data["fold_change"] = data["raw_power"] / baseline[:, None]
    data["band_tolerance"] = scn.BAND_TOLERANCE
    data["convention"] = "raw |rFFT|^2; no mean subtraction; no /N or /N^2; summed +/-5% period bands"
    return data


def write_table(name, data):
    with (DATA / f"{name}_rhythm_power.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["parameter", "steepness", "target_period_h", "band_low_h", "band_high_h",
                         "FFT_bin_count", "raw_band_power", "fold_of_own_default_power",
                         "percent_of_all_oscillatory_power"])
        for column, value in enumerate(data["parameter_values"]):
            for row, period in enumerate(PERIODS_H):
                writer.writerow([data["parameter_key"], value, period,
                                 data["band_lower_hours"][row], data["band_upper_hours"][row],
                                 data["band_bin_counts"][row], data["raw_power"][row, column],
                                 data["fold_change"][row, column],
                                 100 * data["shares_of_total_oscillatory_power"][row, column]])


def make_figure(name, data, relative=True):
    if name in SPECS:
        _, label, default = SPECS[name]
    else:
        label, default = str(data["parameter_label"]), float(data["baseline_value"])
    values = data["parameter_values"]
    power = data["fold_change"] if relative else data["raw_power"]
    daily_share = 100 * data["shares_of_total_oscillatory_power"][-1]
    low, high = scn.FOLD_LIMITS
    if relative:
        norm, cmap = TwoSlopeNorm(vmin=low, vcenter=1, vmax=high), "RdBu_r"
    else:
        norm, cmap = LogNorm(vmin=power.min(), vmax=power.max()), "viridis"
    with plt.rc_context({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "font.family": "DejaVu Sans"}):
        fig = plt.figure(figsize=(13, 9.5), facecolor="white")
        grid = fig.add_gridspec(2, 2, width_ratios=[1, .035], height_ratios=[3.2, 1.25],
                               left=.22, right=.83 if relative else .92, top=.80,
                               bottom=.15, hspace=.25, wspace=.05)
        ax, color_ax = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])
        share_ax = fig.add_subplot(grid[1, 0], sharex=ax)
        fig.suptitle(f"E2 rhythms vs {label}", x=.085, y=.965, ha="left",
                     fontsize=23, fontweight="bold")
        fig.text(.085, .915, "Power within ±5% of each rhythm's period; 1 h band = 57–63 min",
                 fontsize=13, color="#444444")
        description = (f"Fold change from each band's own default power (steepness {default:g}): "
                       "blue = weaker; white = 1×; red = stronger") if relative else (
                       "Absolute rhythm power; one shared logarithmic color scale")
        fig.text(.085, .868, description, fontsize=11, color="#555555")
        scopes = {
            "lh_desensitization": "Only LH desensitization varies; the shared central exponent stays at 2.36.",
            "central_hill": "Shared-n experiment: E2→N feedback, N→pulse timing and N→pulse amplitude change together.",
            "e2_feedback": "Isolated E2→N feedback only: both N-to-pulse exponents stay at 2.36.",
        }
        scope = str(data["scope_note"]) if "scope_note" in data else scopes[name]
        fig.text(.085, .835, scope, fontsize=10.5, color="#555555")

        # Actual x coordinates preserve the extra, nonuniform E2 default at 2.36.
        mesh = ax.pcolormesh(values, np.arange(6), power, shading="nearest", cmap=cmap, norm=norm)
        labels = ([f"{p:g} h ({row.min():.3g}–{row.max():.3g}×)"
                   for p, row in zip(PERIODS_H, power)] if relative else [f"{p:g} h" for p in PERIODS_H])
        ax.set_yticks(np.arange(6), labels=labels)
        ax.set(ylim=(5.5, -.5), ylabel="E2 rhythm and strength range")
        ax.tick_params(axis="x", labelbottom=False, bottom=False)
        for boundary in np.arange(.5, 5.5):
            ax.axhline(boundary, color="#777777", alpha=.28, lw=.8)
        if relative:
            below, above = np.any(power < low), np.any(power > high)
            extension = "both" if below and above else "min" if below else "max" if above else "neither"
            bar = fig.colorbar(mesh, cax=color_ax, ticks=[.5, .75, 1, 1.5, 2, 2.5, 3], extend=extension)
            bar.ax.set_yticklabels(["0.5×", "0.75×", "1× (baseline)", "1.5×", "2×", "2.5×", "3×"])
            bar.minorticks_off()
            bar.set_label("Band power / baseline band power")
        else:
            fig.colorbar(mesh, cax=color_ax, label="FFT power |rFFT|² (log scale)")
        for panel in (ax, share_ax):
            panel.axvline(default, color="#777777", linestyle="--", linewidth=1.1, alpha=.9)
        alignment = "right" if default == values[-1] else "center"
        ax.text(default, -.67, f"baseline {default:g}", color="#555555", ha=alignment, fontsize=10)
        share_ax.plot(values, daily_share, color="#9a5429", linewidth=2, marker="o", markersize=4)
        share_ax.set(xlabel=label, ylabel="24 h band share of\nall oscillatory power", xlim=(.9, 5.1))
        share_ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
        share_ax.set_xticks(GRID, labels=[f"{v:g}" for v in GRID])
        share_ax.tick_params(axis="x", labelsize=9)
        share_ax.grid(axis="y", alpha=.2)
        share_ax.margins(y=.35)
        lower, upper = share_ax.get_ylim()
        share_ax.set_ylim(max(0, lower), min(100, upper))
        for index, alignment in ((0, "left"), (-1, "right")):
            share_ax.annotate(f"{daily_share[index]:.1f}%", (values[index], daily_share[index]),
                              xytext=(0, 9), textcoords="offset points", ha=alignment,
                              fontsize=11, fontweight="bold", color="#9a5429")
        clock = int(data.get("start_clock_hour", 7))
        fig.text(.085, .082, f"Raw E2 every 7 min for 3 days from {clock:02d}:00 after 96 h warmup; no smoothing. "
                 "Only the named parameter varies.", fontsize=9.5, color="#555555")
        fig.text(.085, .055, "FFT bins per ±5% band: 1 h = 7; 2 h = 3; 4, 8, 12, 24 h = 1 each. "
                 "Colorbar tips include values below 0.5× and above 3×.", fontsize=9.5, color="#555555")
        fig.text(.085, .028, "Ranges show minimum–maximum strength relative to default across this sweep. "
                 "The 24 h share uses all oscillatory power.", fontsize=9.5, color="#555555")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse", action="store_true")
    parser.add_argument("--raw", action="store_true")
    parser.add_argument("--parameter", choices=["all", *SPECS], default="all")
    args = parser.parse_args()
    baseline = None if args.reuse else sample_model(dict(model.REFERENCE))
    names = SPECS if args.parameter == "all" else [args.parameter]
    for name in names:
        data = analyze(load_sweep(name) if args.reuse else calculate_sweep(name, baseline))
        np.savez_compressed(DATA / f"{name}_rhythm_heatmap.npz", **data)
        write_table(name, data)
        fig = make_figure(name, data, relative=not args.raw)
        output = FIGURES / f"{name}_rhythm_heatmap{'_raw' if args.raw else ''}.png"
        fig.savefig(output, dpi=180, facecolor="white")
        plt.close(fig)
        print(f"Saved: {output}", flush=True)


if __name__ == "__main__":
    main()
