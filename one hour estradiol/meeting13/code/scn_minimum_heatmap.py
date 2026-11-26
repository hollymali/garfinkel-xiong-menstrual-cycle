"""Plot E2 power within +/-5% of 1, 2, 4, 8, 12, and 24 h as fold changes.

Run: python "meeting13/code/scn_minimum_heatmap.py"
Redraw saved data: python "meeting13/code/scn_minimum_heatmap.py" --reuse
Use --raw to save an additional view of absolute FFT power.
Requires NumPy, Matplotlib, and the sibling scn_sinusoid_comparison.py.

Default sweep: SCN minimum 25 through 45, in steps of 1. All other model
parameters remain at the current baseline, including SCN maximum 277.
Each column is a separate ODE simulation, not an interpolation between runs.

The ODE integration step is 1.5 s. After a 96 h warmup, take 618 raw E2
samples every 7 min over three days starting at 07:00. No smoothing.
Compute |rFFT|^2 directly, without mean subtraction or division by N or N^2.
Sum the existing FFT bins whose periods lie
within +/-5% of each target PERIOD (not frequency). For 1 h this is 57-63 min.
Divide each band's summed power by that same band's power at SCN minimum 35.
Display the fold change on a shared diverging color scale: 0.5x to 3x,
white centered at 1x. Each row is labeled with its minimum-maximum fold
change across the SCN sweep; colorbar tips mark values outside the displayed range. The two color halves
are linear on either side of 1x (TwoSlopeNorm), rather than logarithmic.
The saved raw simulation traces retain their original sampling windows.

The lower plot measures circadian prominence as power in the 24 h +/-5% band
divided by ALL nonzero-frequency power, not just the six displayed bands.
Calculate these shares directly from raw powers, excluding DC and using
half weight for Nyquist because it has no negative-frequency partner.
No sample-count normalization is needed for these ratios. At this record length, the
bands contain 7, 3, 1, 1, 1, 1 bins respectively. This is a sum of resolved
FFT bins, without zero padding, interpolation, or assumed peak shapes.
"""

from common_paths import DATA, FIGURES

import argparse
import csv
import hashlib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
from matplotlib.ticker import PercentFormatter
import numpy as np

import scn_sinusoid_comparison as model


DATA_PATH = DATA / "scn_minimum_heatmap.npz"
PNG_PATH = FIGURES / "scn_minimum_rhythm_heatmap.png"
RAW_PNG_PATH = FIGURES / "scn_minimum_rhythm_heatmap_raw.png"
CSV_PATH = DATA / "scn_minimum_rhythm_power.csv"
SCN_MINIMA = np.arange(25, 46, 1)
PERIODS_H = np.array([1., 2., 4., 8., 12., 24.])
BAND_TOLERANCE = 0.05  # Relative to period: 1 h +/- 3 min, 24 h +/- 1.2 h.
FOLD_LIMITS = (0.5, 3.0)


def oscillatory_weights(n):
    """Weights for power shares only; absolute FFT powers remain unscaled."""
    weights = np.ones(n // 2 + 1)
    weights[0] = 0  # The constant component is not an oscillation.
    if n % 2 == 0:
        weights[-1] = 0.5  # Nyquist has no negative-frequency partner.
    return weights


def calculate_sweep():
    """Run the unchanged model once per SCN minimum and measure its spectrum."""
    samples = []
    for index, minimum in enumerate(SCN_MINIMA):
        time, e2 = model.simulate_e2(scn_min=int(minimum))
        hours, sampled = model.sample_comparison(time, e2)
        samples.append(sampled)
        print(f"Completed {index + 1}/{len(SCN_MINIMA)}: SCN minimum {minimum}", flush=True)
    samples = np.array(samples)
    if not np.isfinite(samples).all():
        raise ValueError("All simulations must produce finite E2 samples.")

    n = samples.shape[1]
    frequency = np.fft.rfftfreq(n, d=model.SAMPLE_MINUTES / 60)
    coefficients = np.fft.rfft(samples, axis=1)
    raw_power = np.abs(coefficients)**2
    oscillatory = raw_power * oscillatory_weights(n)
    total_oscillatory = oscillatory.sum(axis=1)
    total_variance = samples.var(axis=1)  # Separate descriptive statistic, not FFT power.

    bins = np.abs(frequency[:, None] - 1 / PERIODS_H).argmin(axis=0)
    # Rows are rhythms, columns are SCN minima, matching the displayed axes.
    powers = raw_power[:, bins].T
    shares = (oscillatory[:, bins] / total_oscillatory[:, None]).T
    np.savez_compressed(
        DATA_PATH, scn_minima=SCN_MINIMA, periods_h=PERIODS_H,
        actual_periods_h=1 / frequency[bins], raw_power=powers,
        shares_of_total_oscillatory_power=shares, total_variance=total_variance,
        e2_samples=samples, hours=hours, sample_minutes=model.SAMPLE_MINUTES,
        warmup_hours=model.WARMUP_H, start_clock_hour=7,
        convention="raw |rFFT|^2; no mean subtraction; no /N or /N^2; nearest frequency bin",
        model_sha256=hashlib.sha256(Path(model.MODEL.__file__).read_bytes()).hexdigest())
    return load_sweep()


def load_sweep():
    with np.load(DATA_PATH, allow_pickle=False) as saved:
        result = {key: saved[key] for key in saved.files}
    np.testing.assert_array_equal(result["scn_minima"], SCN_MINIMA)
    np.testing.assert_array_equal(result["periods_h"], PERIODS_H)
    current_hash = hashlib.sha256(Path(model.MODEL.__file__).read_bytes()).hexdigest()
    if result["model_sha256"].item() != current_hash:
        raise ValueError("The model has changed. Rerun without --reuse to refresh the sweep.")
    if result["raw_power"].shape != (6, len(SCN_MINIMA)):
        raise ValueError("Unexpected power grid shape.")
    return result


def relative_to_baseline(data):
    """Divide each row by its own power at the baseline SCN minimum of 35."""
    columns = np.flatnonzero(data["scn_minima"] == 35)
    if len(columns) != 1:
        raise ValueError("The sweep must contain exactly one SCN minimum 35 column.")
    baseline = data["raw_power"][:, columns[0]]
    if np.any(~np.isfinite(baseline)) or np.any(baseline <= 0):
        raise ValueError("Each rhythm must have finite positive baseline power.")
    return data["raw_power"] / baseline[:, None]


def sum_period_bands(data):
    """Sum resolved power in +/-5% period bands from the saved raw E2 traces."""
    samples = data["e2_samples"]
    n = samples.shape[1]
    frequency = np.fft.rfftfreq(n, d=float(data["sample_minutes"]) / 60)
    periods = np.full(len(frequency), np.inf)
    periods[1:] = 1 / frequency[1:]  # Exclude DC from every finite period band.
    power = np.abs(np.fft.rfft(samples, axis=1))**2
    oscillatory = power * oscillatory_weights(n)
    total_oscillatory = oscillatory.sum(axis=1)

    lower = data["periods_h"] * (1 - BAND_TOLERANCE)
    upper = data["periods_h"] * (1 + BAND_TOLERANCE)
    masks = (periods[None, :] >= lower[:, None]) & (periods[None, :] <= upper[:, None])
    counts = masks.sum(axis=1)
    if np.any(counts == 0):
        raise ValueError("A requested period band contains no resolved FFT bins.")
    result = dict(data)
    result["raw_power"] = np.array([power[:, mask].sum(axis=1) for mask in masks])
    result["shares_of_total_oscillatory_power"] = np.array(
        [oscillatory[:, mask].sum(axis=1) / total_oscillatory for mask in masks])
    result["total_variance"] = samples.var(axis=1)
    result["convention"] = "raw |rFFT|^2; no mean subtraction; no /N or /N^2; summed +/-5% period bands"
    result["band_lower_hours"], result["band_upper_hours"] = lower, upper
    result["band_bin_counts"] = counts
    result["included_period_min_hours"] = np.array([periods[mask].min() for mask in masks])
    result["included_period_max_hours"] = np.array([periods[mask].max() for mask in masks])
    return result


def write_table(data):
    """Save band definitions, summed powers, and fold changes shown in the map."""
    relative = relative_to_baseline(data)
    with CSV_PATH.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["SCN_minimum", "target_period_hours", "band_lower_hours",
                         "band_upper_hours", "FFT_bin_count", "included_period_min_hours",
                         "included_period_max_hours", "raw_band_FFT_power",
                         "percent_of_all_oscillatory_power", "fold_of_own_baseline_at_SCN35"])
        for column, minimum in enumerate(data["scn_minima"]):
            for row, period in enumerate(data["periods_h"]):
                writer.writerow([int(minimum), period, data["band_lower_hours"][row],
                                 data["band_upper_hours"][row], data["band_bin_counts"][row],
                                 data["included_period_min_hours"][row],
                                 data["included_period_max_hours"][row],
                                 data["raw_power"][row, column],
                                 100 * data["shares_of_total_oscillatory_power"][row, column],
                                 relative[row, column]])


def make_figure(data, relative=True):
    minima = data["scn_minima"]
    power = relative_to_baseline(data) if relative else data["raw_power"]
    daily_share = 100 * data["shares_of_total_oscillatory_power"][-1]
    with plt.rc_context({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "font.family": "DejaVu Sans"}):
        fig = plt.figure(figsize=(13, 9.5), facecolor="white")
        grid = fig.add_gridspec(2, 2, width_ratios=[1, 0.035],
                               height_ratios=[3.2, 1.25], left=0.20,
                               right=0.83 if relative else 0.92,
                               top=0.80, bottom=0.15, hspace=0.25, wspace=0.05)
        ax = fig.add_subplot(grid[0, 0])
        color_ax = fig.add_subplot(grid[0, 1])
        share_ax = fig.add_subplot(grid[1, 0], sharex=ax)

        fig.suptitle("E2 rhythms as SCN minimum increases", x=0.085, y=0.965,
                     ha="left", fontsize=23, fontweight="bold")
        fig.text(0.085, 0.915,
                 "Power within ±5% of each rhythm's period; 1 h band = 57–63 min",
                 fontsize=13, color="#444444")
        scale_description = (
            "Fold change from each band's own baseline at SCN min 35: "
            "blue = weaker; white = 1×; red = stronger"
            if relative else
            "Heat map: brighter = stronger absolute rhythm power; one shared logarithmic color scale")
        fig.text(0.085, 0.868, scale_description,
                 fontsize=11, color="#555555")

        low = FOLD_LIMITS[0] if relative else 10**np.floor(np.log10(power.min()))
        high = FOLD_LIMITS[1] if relative else 10**np.ceil(np.log10(power.max()))
        mesh = ax.imshow(power, origin="upper", aspect="auto", interpolation="nearest",
                         extent=[minima[0] - 0.5, minima[-1] + 0.5, 5.5, -0.5],
                         cmap="RdBu_r" if relative else "viridis",
                         norm=TwoSlopeNorm(vmin=low, vcenter=1, vmax=high)
                         if relative else LogNorm(vmin=low, vmax=high))
        period_labels = ([f"{p:g} h ({row.min():.2f}–{row.max():.2f}×)"
                          for p, row in zip(data["periods_h"], power)]
                         if relative else [f"{p:g} h" for p in data["periods_h"]])
        ax.set_yticks(np.arange(6), labels=period_labels)
        ax.set_ylabel("E2 rhythm and strength range")
        ax.tick_params(axis="x", labelbottom=False, bottom=False)
        for boundary in np.arange(0.5, 5.5, 1):
            ax.axhline(boundary, color="#777777" if relative else "white", alpha=0.28, lw=0.8)
        if relative:
            below, above = np.any(power < low), np.any(power > high)
            extension = "both" if below and above else "min" if below else "max" if above else "neither"
            bar = fig.colorbar(mesh, cax=color_ax, ticks=[0.5, 0.75, 1, 1.5, 2, 2.5, 3],
                               extend=extension)
            bar.ax.set_yticklabels(["0.5×", "0.75×", "1× (baseline)", "1.5×",
                                    "2×", "2.5×", "3×"])
            bar.minorticks_off()
            bar.set_label("Band power / baseline band power")
        else:
            fig.colorbar(mesh, cax=color_ax, label="FFT power |rFFT|² (log scale)")

        for panel in (ax, share_ax):
            panel.axvline(35, color="#777777" if relative or panel is share_ax else "white",
                          linestyle="--", linewidth=1.1, alpha=0.9)
        ax.text(35, -0.67, "baseline 35", color="#555555", ha="center", fontsize=10)
        share_ax.plot(minima, daily_share, color="#9a5429", linewidth=2,
                      marker="o", markersize=4)
        share_ax.set(xlabel="SCN minimum", ylabel="24 h band share of\nall oscillatory power",
                     xlim=(minima[0] - 0.5, minima[-1] + 0.5))
        share_ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
        share_ax.set_xticks(minima)
        share_ax.tick_params(axis="x", labelsize=9)
        share_ax.grid(axis="y", alpha=0.2)
        share_ax.margins(y=0.35)
        for index, alignment in ((0, "left"), (-1, "right")):
            share_ax.annotate(f"{daily_share[index]:.1f}%", (minima[index], daily_share[index]),
                              xytext=(0, 9), textcoords="offset points", ha=alignment,
                              fontsize=11, fontweight="bold", color="#9a5429")
        fig.text(0.085, 0.082,
                 "Raw E2 every 7 min for 3 days after 96 h warmup; no smoothing. "
                 "Each column is a separate simulation; baseline SCN minimum = 35.",
                 fontsize=9.5, color="#555555")
        fig.text(0.085, 0.055,
                 "FFT bins per ±5% band: 1 h = 7; 2 h = 3; 4, 8, 12, 24 h = 1 each. "
                 "Colorbar tips include values below 0.5× and above 3×.", fontsize=9.5, color="#555555")
        fig.text(0.085, 0.028,
                 "Ranges beside each hour show minimum–maximum strength relative to baseline across the sweep. "
                 "The 24 h share uses all oscillatory power as its denominator.", fontsize=9.5, color="#555555")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse", action="store_true", help="Redraw the saved sweep without simulations.")
    parser.add_argument("--raw", action="store_true", help="Save the absolute-band-power view instead of fold changes.")
    args = parser.parse_args()
    cached = load_sweep() if args.reuse else calculate_sweep()
    data = sum_period_bands(cached)
    write_table(data)
    figure = make_figure(data, relative=not args.raw)
    output_path = RAW_PNG_PATH if args.raw else PNG_PATH
    figure.savefig(output_path, dpi=180, facecolor="white")
    plt.close(figure)
    shares = 100 * data["shares_of_total_oscillatory_power"][-1]
    print("24 h band share of all oscillatory power:")
    for minimum, share in zip(data["scn_minima"], shares):
        print(f"  SCN minimum {minimum}: {share:.4f}%")
    print(f"Strictly nondecreasing over the sweep: {bool(np.all(np.diff(shares) >= 0))}")
    print(f"Saved: {output_path}")
    print(f"Saved: {CSV_PATH}")
    print(f"Saved: {DATA_PATH}")


if __name__ == "__main__":
    main()
