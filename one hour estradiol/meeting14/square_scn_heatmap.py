"""Run this file to sweep square-wave SCN minimum and save the E2 heatmap.

Requires numpy and matplotlib. All output goes beside this script.
FFT settings and the blue/white/red scale match Meeting 13.
Each band is divided by its original sinusoidal SCN baseline power.
"""

from pathlib import Path
import rhythm_knockout_model as cosine_model
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import PercentFormatter
import numpy as np
import MODEL


HERE = Path(__file__).resolve().parent
SCN_MINIMA = np.arange(25, 46)
PERIODS_H = np.array([1., 2., 4., 8., 12., 24.])


def main(samples=None):
    """Optionally pass square-wave samples from the same 07:00 analysis window."""
    # Keep every 280th solver value: 1.5 seconds -> 7 minutes.
    # Preserve the 07:00 sampling window for this sweep.
    first = round(MODEL.WARMUP_H / MODEL.STEP_H)
    stop = first + round(MODEL.OUTPUT_H / MODEL.STEP_H)
    if samples is None:
        samples = []
        for minimum in SCN_MINIMA:
            trace = MODEL.simulate_endocrine(**dict(MODEL.REFERENCE, scn_min=minimum))
            samples.append(trace["E2"][first:stop:280])
            print(f"Finished SCN minimum {minimum}", flush=True)
    samples = np.array(samples)
    assert samples.shape == (21, 618) and np.isfinite(samples).all()

    # Raw |rFFT|^2, with no detrending or normalization, as in Meeting 13.
    power = np.abs(np.fft.rfft(samples, axis=1))**2
    frequency = np.fft.rfftfreq(samples.shape[1], d=7 / 60)
    periods = np.full(len(frequency), np.inf)
    periods[1:] = 1 / frequency[1:]
    bands = (periods >= 0.95 * PERIODS_H[:, None]) & (periods <= 1.05 * PERIODS_H[:, None])
    band_power = np.array([power[:, band].sum(axis=1) for band in bands])
    # Original sinusoidal SCN: min 35, max 277, peak 23:48, same sampling.
    baseline_trace = cosine_model.simulate_endocrine(**cosine_model.REFERENCE)
    baseline_samples = baseline_trace["E2"][first:stop:280]
    assert baseline_samples.shape == (618,) and np.isfinite(baseline_samples).all()
    baseline_power = np.abs(np.fft.rfft(baseline_samples))**2
    baseline_band_power = np.array([baseline_power[band].sum() for band in bands])
    assert np.all(baseline_band_power > 0)
    fold = band_power / baseline_band_power[:, None]

    # Exclude the constant (DC) term; Nyquist has only one frequency partner.
    weights = np.ones(power.shape[1])
    weights[0], weights[-1] = 0, 0.5
    daily_share = 100 * band_power[-1] / (power * weights).sum(axis=1)
    np.testing.assert_array_equal(bands.sum(axis=1), [7, 3, 1, 1, 1, 1])
    np.savez_compressed(HERE / "square_scn_power.npz", scn_minima=SCN_MINIMA,
                        periods_h=PERIODS_H, e2_samples=samples, power=power,
                        frequency_per_h=frequency, band_power=band_power,
                        fold=fold, daily_share_percent=daily_share,
                        scn_phase=MODEL.REFERENCE["scn_phase"], scn_max=MODEL.REFERENCE["scn_max"],
                        baseline_e2_samples=baseline_samples, baseline_band_power=baseline_band_power,
                        baseline_description="Sinusoidal SCN: min 35, max 277, peak 23:48")
    rows = [[minimum, period, band_power[r, c], fold[r, c], daily_share[c]]
            for c, minimum in enumerate(SCN_MINIMA) for r, period in enumerate(PERIODS_H)]
    np.savetxt(HERE / "square_scn_power.csv", rows, delimiter=",", comments="",
               header="scn_min,target_period_h,raw_band_power,fold_of_sinusoidal_scn35,24h_share_percent")

    fig = plt.figure(figsize=(13, 9.5), facecolor="white")
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 0.035], height_ratios=[3.2, 1.25],
                           left=0.20, right=0.83, top=0.79, bottom=0.16, hspace=0.40, wspace=0.05)
    ax = fig.add_subplot(grid[0, 0])
    color_ax = fig.add_subplot(grid[0, 1])
    share_ax = fig.add_subplot(grid[1, 0], sharex=ax)
    fig.suptitle("Square-wave SCN: E2 rhythm power", x=0.08, y=0.96,
                 ha="left", fontsize=23, fontweight="bold")
    fig.text(0.08, 0.91, "SCN high (277): 20:00-08:00; low (25-45): 08:00-20:00", fontsize=13)
    fig.text(0.08, 0.865, "Power within ±5% of each period, relative to the sinusoidal baseline at SCN min 35.", fontsize=11)
    mesh = ax.imshow(fold, aspect="auto", interpolation="nearest", extent=[24.5, 45.5, 5.5, -0.5],
                     cmap="RdBu_r", norm=TwoSlopeNorm(vmin=0.5, vcenter=1, vmax=3))
    ax.set_yticks(range(6), labels=[f"{p:g} h ({row.min():.2f}–{row.max():.2f}x)"
                                  for p, row in zip(PERIODS_H, fold)])
    ax.set_ylabel("E2 rhythm and strength range")
    ax.set(xlabel="SCN minimum", xticks=SCN_MINIMA)
    ax.tick_params(axis="x", labelbottom=True, bottom=True, labelsize=9)
    for boundary in np.arange(0.5, 5.5):
        ax.axhline(boundary, color="gray", alpha=0.28, lw=0.8)
    extension = "both" if fold.min() < 0.5 and fold.max() > 3 else "min" if fold.min() < 0.5 else "max" if fold.max() > 3 else "neither"
    bar = fig.colorbar(mesh, cax=color_ax, extend=extension, ticks=[0.5, 0.75, 1, 1.5, 2, 2.5, 3])
    bar.ax.set_yticklabels(["0.5x", "0.75x", "1x (baseline)", "1.5x", "2x", "2.5x", "3x"])
    bar.set_label("Band power / sinusoidal baseline band power")
    ax.text(35, -0.67, "SCN min 35", ha="center", color="#555555")
    share_ax.plot(SCN_MINIMA, daily_share, "o-", color="#9a5429", markersize=4)
    share_ax.set(xlabel="SCN minimum", ylabel="24 h band share of\nall oscillatory power", xticks=SCN_MINIMA)
    share_ax.yaxis.set_major_formatter(PercentFormatter())
    share_ax.tick_params(axis="x", labelsize=9)
    share_ax.grid(axis="y", alpha=0.2)
    share_ax.margins(y=0.25)
    for panel in (ax, share_ax):
        panel.axvline(35, color="gray", linestyle="--", lw=1.1)
    fig.text(0.08, 0.085, "3 days from 07:00 after 96 h warmup; raw E2 every 7 min; no smoothing or detrending.", fontsize=10)
    fig.text(0.08, 0.055, "Blue = weaker; white = baseline; red = stronger. Colorbar tips mark values outside 0.5–3x.", fontsize=10)
    fig.text(0.08, 0.025, "SCN waveform and phase changed; other parameters match Meeting 13. Each column is a separate simulation.", fontsize=10)
    fig.savefig(HERE / "square_scn_minimum_heatmap.png", dpi=180)
    plt.close(fig)
    print("Saved heatmap, FFT data, and CSV in", HERE)


if __name__ == "__main__":
    main()
