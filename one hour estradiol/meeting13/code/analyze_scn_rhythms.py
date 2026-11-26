"""Identify which E2 rhythms respond to SCN minimum 25, 35, and 45.

Run: python "meeting13/code/analyze_scn_rhythms.py"
Use --reuse-samples to redraw the samples saved by an earlier run.
Requires NumPy, Matplotlib, and the sibling scn_sinusoid_comparison.py.

Uses exactly the comparison figure's unsmoothed, seven-minute E2 samples:
96-hour warmup, then 618 samples over three days starting at 07:00.
Only SCN minimum changes. The solver remains at a 1.5-second Euler step.

Two complementary calculations:
1. Direct FFT of the raw samples, no mean subtraction, taper or detrending.
   Power is |rFFT|^2 with no division by N or N^2, including in the chart.
   The 618-point
   FFT has a 72.1-hour DFT duration, so nominal 12/8/6/4-hour bins actually
   correspond to approximately 12.017/8.011/6.008/4.006 hours.
2. Ordinary least-squares fits at exact periods: offset + 24-hour sine/cosine,
   then offset + 24/12/8/6/4-hour sine/cosine terms. Compare median absolute
   residuals and mean-square residuals. Squared residuals support an additive
   power interpretation; median absolute residuals do not.

Neither method establishes separate biological oscillators. Results describe
the sampled E2 waveform in these three deterministic model runs.
"""

from common_paths import DATA, FIGURES, CHECKS

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

import scn_sinusoid_comparison as model


HERE = Path(__file__).resolve().parent
SAMPLES = DATA / "scn_rhythm_samples.npz"
MINIMA = np.array([25, 35, 45])
TARGET_PERIODS = (1, 2, 3, 4, 6, 8, 12, 24)
LONG_PERIODS = (12, 8, 6, 4)
LONG_LABELS = "12, 8, 6, and 4 h"


def get_samples(reuse=False):
    """Simulate each condition, or explicitly reuse the saved raw samples."""
    if reuse:
        with np.load(SAMPLES, allow_pickle=False) as saved:
            hours = saved["hours"]
            traces = saved["e2"]
            np.testing.assert_array_equal(saved["scn_minima"], MINIMA)
    else:
        traces = []
        for minimum in MINIMA:
            time, e2 = model.simulate_e2(scn_min=int(minimum))
            hours, sampled = model.sample_comparison(time, e2)
            traces.append(sampled)
            print(f"Simulated SCN minimum {minimum}", flush=True)
        traces = np.array(traces)
        np.savez_compressed(
            SAMPLES, hours=hours, e2=traces, scn_minima=MINIMA,
            sample_minutes=model.SAMPLE_MINUTES, warmup_hours=model.WARMUP_H,
            start_clock_hour=7,
            model_sha256=hashlib.sha256(Path(model.MODEL.__file__).read_bytes()).hexdigest())
    if traces.shape != (3, 618) or not np.isfinite(traces).all():
        raise ValueError("Expected three complete finite, 618-point E2 traces.")
    np.testing.assert_allclose(hours, np.arange(618) * 7 / 60, rtol=0, atol=1e-12)
    return hours, traces


def fit_periods(hours, trace, periods):
    """Fit offset and sine/cosine pairs jointly at the specified exact periods."""
    columns = [np.ones(len(hours))]
    for period in periods:
        angle = 2 * np.pi * hours / period
        columns.extend((np.sin(angle), np.cos(angle)))
    basis = np.column_stack(columns)
    coefficients = np.linalg.lstsq(basis, trace, rcond=None)[0]
    residual = trace - basis @ coefficients
    return {
        "periods_h": list(periods),
        "median_absolute_gap_pg_ml": float(np.median(np.abs(residual))),
        "mean_absolute_gap_pg_ml": float(np.mean(np.abs(residual))),
        "mean_square_gap_pg_ml_squared": float(np.mean(residual**2)),
    }


def analyze(hours, traces):
    n = len(hours)
    frequency = np.fft.rfftfreq(n, d=7 / 60)
    coefficients = np.fft.rfft(traces, axis=1)
    raw_power = np.abs(coefficients)**2

    rows = []
    fits = []
    for index, minimum in enumerate(MINIMA):
        fundamental_bin = int(np.argmin(abs(frequency - 1 / 24)))
        for period in TARGET_PERIODS:
            bin_index = int(np.argmin(abs(frequency - 1 / period)))
            rows.append({
                "scn_minimum": int(minimum), "target_period_h": period,
                "actual_fft_period_h": float(1 / frequency[bin_index]),
                "raw_fft_power": float(raw_power[index, bin_index]),
                "power_relative_to_24h": float(raw_power[index, bin_index]
                                               / raw_power[index, fundamental_bin]),
            })
        daily = fit_periods(hours, traces[index], (24,))
        extended = fit_periods(hours, traces[index], (24,) + LONG_PERIODS)
        single_additions = {
            str(period): fit_periods(hours, traces[index], (24, period))
            for period in LONG_PERIODS
        }
        fits.append({"scn_minimum": int(minimum), "daily_fit": daily,
                     "daily_plus_long_harmonics": extended,
                     "daily_plus_one_harmonic": single_additions})

    key = "mean_square_gap_pg_ml_squared"
    daily_difference = fits[0]["daily_fit"][key] - fits[2]["daily_fit"][key]
    remaining_difference = (fits[0]["daily_plus_long_harmonics"][key]
                            - fits[2]["daily_plus_long_harmonics"][key])
    explained_fraction = 1 - remaining_difference / daily_difference
    return {
        "method": "618 unsmoothed seven-minute samples; same runs as the E2 comparison",
        "fft_power": rows, "fits": fits,
        "25_vs_45_mean_square_departure_difference": daily_difference,
        "fraction_of_that_difference_removed_by_long_harmonic_fit": explained_fraction,
        "interpretation": "This fraction concerns mean-square departures, not additive shares of median gaps.",
    }


def create_figure(results):
    power = {(row["scn_minimum"], row["target_period_h"]):
             row["raw_fft_power"] for row in results["fft_power"]}
    fits = results["fits"]
    colors = [model.COLORS[int(minimum)] for minimum in MINIMA]
    with plt.rc_context({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "font.family": "DejaVu Sans"}):
        fig, axes = plt.subplots(1, 2, figsize=(14, 7),
                                 gridspec_kw={"width_ratios": [1.2, 1]})
        fig.subplots_adjust(left=0.07, right=0.98, top=0.72, bottom=0.25, wspace=0.29)
        fig.suptitle("Which E2 rhythms change with SCN minimum?", x=0.07,
                     y=0.97, ha="left", fontsize=22, fontweight="bold")
        fig.text(0.07, 0.91, "12 h changes most in absolute power; 8 h changes most proportionally.",
                 fontsize=13, color="#444444")
        handles = [Patch(facecolor=color, label=f"SCN minimum {minimum}"
                         + (" (baseline)" if minimum == 35 else ""))
                   for minimum, color in zip(MINIMA, colors)]
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.062, 0.865),
                   ncol=3, frameon=False)

        ax = axes[0]
        x = np.arange(len(LONG_PERIODS))
        width = 0.23
        for i, (minimum, color) in enumerate(zip(MINIMA, colors)):
            values = [power[int(minimum), period] for period in LONG_PERIODS]
            ax.bar(x + (i - 1) * width, values, width=width, color=color, zorder=3)
        for j, period in enumerate(LONG_PERIODS):
            ratio = power[25, period] / power[45, period]
            top = max(power[int(m), period] for m in MINIMA)
            ax.text(j, top * 1.03, f"{ratio:.1f}x", ha="center", fontweight="bold")
        ax.set(xticks=x, xticklabels=[f"{p} h" for p in LONG_PERIODS],
               ylabel="FFT power |rFFT|² (no /N)",
               title="Longer harmonics of the daily wave")
        ax.margins(y=0.18)
        ax.grid(axis="y", alpha=0.18, zorder=0)
        ax.text(0, -0.22, "Labels show power at SCN min 25 / power at SCN min 45.\n"
                "The 4 h response is smaller and is not monotonic across all three runs.",
                transform=ax.transAxes, fontsize=10, color="#555555", va="top")

        ax = axes[1]
        x = np.arange(len(MINIMA))
        median_key = "median_absolute_gap_pg_ml"
        daily = [row["daily_fit"][median_key] for row in fits]
        extended = [row["daily_plus_long_harmonics"][median_key] for row in fits]
        first = ax.bar(x - 0.18, daily, width=0.34, color=colors, zorder=3)
        second = ax.bar(x + 0.18, extended, width=0.34, color=colors, alpha=0.4,
                        hatch="//", edgecolor="#555555", linewidth=0.4, zorder=3)
        ax.bar_label(first, fmt="%.2f", padding=4, fontsize=10)
        ax.bar_label(second, fmt="%.2f", padding=4, fontsize=10)
        ax.set(xticks=x, xticklabels=[str(m) for m in MINIMA], xlabel="SCN minimum",
               ylabel="Median absolute gap (pg/mL)", ylim=(0, 6.7),
               title="How much departure remains?")
        ax.grid(axis="y", alpha=0.18, zorder=0)
        ax.legend(handles=[Patch(facecolor="#777777", label="24 h fit only"),
                           Patch(facecolor="#cccccc", edgecolor="#555555", hatch="//",
                                 label="24 + 12 + 8 + 6 + 4 h fit")],
                  loc="upper right", frameon=False, fontsize=9)
        fraction = results["fraction_of_that_difference_removed_by_long_harmonic_fit"]
        ax.text(0, -0.22, f"These longer harmonics remove {fraction:.0%} of the 25-vs-45 difference\n"
                "in mean-square departure; median gaps are shown above.",
                transform=ax.transAxes, fontsize=10, color="#555555", va="top")

        fig.text(0.07, 0.055, "Same raw E2 data: 7-minute samples over 3 days, after 96 h warmup; no smoothing.\n"
                 "Left: raw |rFFT|² at the nearest bins; no mean subtraction or /N. Right: joint sine fits at exact periods.",
                 fontsize=10, color="#555555", linespacing=1.6)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse-samples", action="store_true")
    args = parser.parse_args()
    hours, traces = get_samples(reuse=args.reuse_samples)
    results = analyze(hours, traces)
    summary_path = CHECKS / "scn_rhythm_summary.json"
    summary_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    figure = create_figure(results)
    output = FIGURES / "scn_rhythm_comparison.png"
    figure.savefig(output, dpi=180, facecolor="white")
    plt.close(figure)
    print("Raw FFT power |rFFT|^2 (no /N), nearest FFT bin:")
    for period in LONG_PERIODS:
        rows = [row for row in results["fft_power"] if row["target_period_h"] == period]
        values = [row["raw_fft_power"] for row in rows]
        print(f"{period:>2} h: SCN 25/35/45 = " + "/".join(f"{v:.4f}" for v in values)
              + f"; 25/45 ratio = {values[0]/values[2]:.3f}")
    print("Long harmonics remove fraction of 25-vs-45 mean-square departure difference:",
          results["fraction_of_that_difference_removed_by_long_harmonic_fit"])
    print(f"Saved: {output}")
    print(f"Saved: {summary_path}")


if __name__ == "__main__":
    main()
