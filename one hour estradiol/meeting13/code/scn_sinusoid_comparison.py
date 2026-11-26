"""Compare seven-minute E2 samples with best-fit 24-hour sine waves.

Run this file in VS Code, or from any directory:
    python "path/to/meeting13/code/scn_sinusoid_comparison.py"
Requirements: numpy and matplotlib (python -m pip install numpy matplotlib).
The PNG is saved in figures/, using the meeting folder's MODEL.py.

Model provenance: the adjacent MODEL.py. No model equations are copied here.
All parameters, initial conditions and integration settings come from that model.
Only scn_min varies between runs: 25, 35 (baseline), and 45.

Analysis conventions:
* Discard 96 hours of warmup; compare 72 hours starting at 07:00.
* Sample E2 directly every seven minutes: keep every 280th solver value.
  There is no smoothing, averaging, or interpolation. The integration step
  remains 1.5 seconds; only the output sampling interval is seven minutes.
  The half-open 72-hour interval contains 618 samples, from 0 to 71 h 59 min.
* Fit offset + a*sin(2*pi*t/24) + b*cos(2*pi*t/24) by ordinary least squares
  across all three days, allowing the offset, amplitude, and phase to vary.
* Report median(abs(sampled E2 - fit)) and mean(abs(sampled E2 - fit)).
  The median gap is NOT the conventional MAD around the signal's own median.

Both the fit and its residual statistics use these same 618 raw E2 samples.
"""

from common_paths import FIGURES

from pathlib import Path

import MODEL

import matplotlib

matplotlib.use("Agg")  # Save reliably without requiring an interactive window.
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


STEP_H = MODEL.STEP_H
WARMUP_H = MODEL.WARMUP_H
COMPARISON_H = 72.0
SAMPLE_MINUTES = 7.0
SCN_MINIMA = (45, 35, 25)
COLORS = {45: "#27834b", 35: "#246bb0", 25: "#d17b22"}
OUTPUT_NAME = "scn_three_day_median_absolute_gap.png"


def simulate_e2(scn_min=MODEL.REFERENCE["scn_min"], duration_h=WARMUP_H + COMPARISON_H + 1):
    """Return the adjacent model's time and E2, including its warmup."""
    trace = MODEL.simulate_retained(
        dict(MODEL.REFERENCE, scn_min=scn_min), warm=0., output=duration_h)
    return trace["time_h"], trace["E2"]


def sample_comparison(time, e2):
    """Select raw solver values every seven minutes over the retained 72 h."""
    sample_h = SAMPLE_MINUTES / 60
    stride = round(sample_h / STEP_H)  # 420 seconds / 1.5 seconds = 280.
    if not np.isclose(stride * STEP_H, sample_h, rtol=0, atol=1e-12):
        raise ValueError("The sample interval must be a whole number of solver steps.")
    first = round(WARMUP_H / STEP_H)
    stop = first + round(COMPARISON_H / STEP_H)
    indices = np.arange(first, stop, stride)
    if indices[-1] >= len(e2):
        raise ValueError("Simulation does not cover the comparison interval.")
    hours = np.arange(len(indices)) * sample_h
    expected_times = WARMUP_H + hours
    if not np.allclose(time[indices], expected_times, rtol=0, atol=1e-10):
        raise ValueError("Solver time grid does not match the requested sample times.")
    return hours, e2[indices]


def fit_daily_sine(hours, sampled_e2):
    """Fit a fixed 24-hour period, then measure absolute residuals in pg/mL."""
    angle = 2 * np.pi * hours / 24
    basis = np.column_stack((np.ones(len(hours)), np.sin(angle), np.cos(angle)))
    coefficients = np.linalg.lstsq(basis, sampled_e2, rcond=None)[0]
    fitted = basis @ coefficients
    absolute_gap = np.abs(sampled_e2 - fitted)
    return fitted, float(np.median(absolute_gap)), float(np.mean(absolute_gap))


def create_figure(comparisons):
    """Draw solid E2 curves, dashed fits, shaded gaps, and a summary table."""
    with plt.rc_context({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "font.family": "DejaVu Sans"}):
        fig = plt.figure(figsize=(14, 9), facecolor="white")
        grid = fig.add_gridspec(2, 1, height_ratios=(4.4, 1.25),
                               left=0.075, right=0.975, bottom=0.11,
                               top=0.83, hspace=0.3)
        ax = fig.add_subplot(grid[0])
        fig.suptitle("Three-day E2 comparison", x=0.075, y=0.965,
                     ha="left", fontsize=23, fontweight="bold")
        fig.text(0.075, 0.917,
                 "Model E2 sampled every 7 minutes and best-fit 24-hour sine waves",
                 fontsize=13, color="#444444")

        for minimum in SCN_MINIMA:
            hours, sampled_e2, fitted, _, _ = comparisons[minimum]
            color = COLORS[minimum]
            ax.fill_between(hours, sampled_e2, fitted, color=color, alpha=0.12,
                            linewidth=0, zorder=1)
            ax.plot(hours, sampled_e2, color=color, linewidth=1.2,
                    marker=".", markersize=2.4, zorder=3)
            ax.plot(hours, fitted, color=color, linewidth=1.7,
                    linestyle=(0, (6, 4)), zorder=4)

        # Separate condition colors from line styles to keep the legend readable.
        condition_handles = [Line2D([0], [0], color=COLORS[m], lw=2.5,
                                    label=f"SCN minimum {m}" + (" (baseline)" if m == 35 else ""))
                             for m in SCN_MINIMA]
        style_handles = [Line2D([0], [0], color="#444444", lw=1.8,
                                marker=".", label="7-minute E2 samples"),
                         Line2D([0], [0], color="#444444", lw=1.8,
                                linestyle="--", label="24-hour sine fit")]
        fig.legend(handles=condition_handles + style_handles, loc="upper left",
                   bbox_to_anchor=(0.068, 0.894), ncol=5, frameon=False,
                   columnspacing=1.6, handlelength=2.7, fontsize=10)

        for boundary in (24, 48):
            ax.axvline(boundary, color="#999999", linestyle=":", lw=1)
        ax.set(xlim=(0, COMPARISON_H), xlabel="Hours from 07:00, after 96-hour warmup",
               ylabel="Estradiol, E2 (pg/mL)")
        ax.set_xticks(np.arange(0, 73, 6))
        ax.grid(axis="y", alpha=0.17)
        ax.margins(y=0.1)
        for day in range(3):
            ax.text((day + 0.5) / 3, 0.97, f"Day {day + 1}",
                    transform=ax.transAxes, ha="center", va="top", color="#666666")

        table_ax = fig.add_subplot(grid[1])
        table_ax.axis("off")
        rows = []
        for minimum in SCN_MINIMA:
            _, _, _, median_gap, mean_gap = comparisons[minimum]
            label = f"{minimum} (baseline)" if minimum == 35 else str(minimum)
            rows.append([label, f"{median_gap:.2f}", f"{mean_gap:.2f}"])
        table = table_ax.table(
            cellText=rows,
            colLabels=["SCN minimum", "Median absolute gap (pg/mL)", "Mean absolute gap (pg/mL)"],
            cellLoc="center", colWidths=[0.23, 0.385, 0.385], bbox=[0.08, 0, 0.84, 1])
        table.auto_set_font_size(False)
        table.set_fontsize(11)
        for (row, col), cell in table.get_celld().items():
            cell.set_edgecolor("#dddddd")
            cell.set_linewidth(0.6)
            if row == 0:
                cell.set_facecolor("#edf0f3")
                cell.set_text_props(weight="bold")
            else:
                cell.set_facecolor("#fafafa" if row % 2 else "white")
                if col == 0:
                    cell.set_text_props(color=COLORS[SCN_MINIMA[row - 1]], weight="bold")

        fig.text(0.075, 0.058,
                 "Shading shows the gaps from each sine fit. "
                 "Fits and statistics use 618 raw E2 samples across 72 hours; no smoothing.",
                 fontsize=10, color="#555555")
        fig.text(0.075, 0.031,
                 "Median absolute gap = median(|E2 - fit|); mean absolute gap = mean(|E2 - fit|). "
                 "These are residual gaps, not MAD around E2's median.",
                 fontsize=10, color="#555555")
    return fig


def main():
    comparisons = {}
    print("SCN minimum   Median absolute gap   Mean absolute gap (pg/mL)", flush=True)
    for minimum in SCN_MINIMA:
        time, e2 = simulate_e2(scn_min=minimum)
        hours, sampled_e2 = sample_comparison(time, e2)
        fitted, median_gap, mean_gap = fit_daily_sine(hours, sampled_e2)
        comparisons[minimum] = (hours, sampled_e2, fitted, median_gap, mean_gap)
        print(f"{minimum:>11}   {median_gap:>19.4f}   {mean_gap:>17.4f}", flush=True)

    figure = create_figure(comparisons)
    output_path = FIGURES / OUTPUT_NAME
    figure.savefig(output_path, dpi=180, facecolor="white")
    plt.close(figure)
    print(f"Saved: {output_path}", flush=True)


if __name__ == "__main__":
    main()
