"""Plot the saved sweep without running the model again.

Run: python meeting12/plot_fft_heatmaps.py [--no-show]
Add --relative for one shared scale showing power relative to each baseline.
The sweep produces fft_heatmaps.npz; this script saves fft_heatmaps.png.
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

DATA_FILE = Path(__file__).resolve().with_name("fft_heatmaps.npz")


def plot_heatmaps(path=DATA_FILE, show=True, relative=False):
    with np.load(path, allow_pickle=False) as data:
        x, y = data["lh_steepness"], data["e2_n_steepness"]
        powers, periods = data["power"], data["periods_h"]
        actual, baseline = data["actual_periods_h"], data["baseline_xy"]
        baseline_power = data["baseline_power"]
    if relative:
        if np.any(baseline_power <= 0):
            raise ValueError("Relative power requires positive baseline power.")
        powers = powers / baseline_power[:, None, None]
    colors = dict(cmap="RdBu_r", norm=LogNorm(vmin=1/8, vmax=8)) if relative else dict(cmap="viridis", vmin=0)
    rows = (len(periods) + 1) // 2
    fig, axes = plt.subplots(rows, 2, figsize=(12, 4.5*rows), constrained_layout=True)
    for ax, period, bin_period, values in zip(axes.flat, periods, actual, powers):
        # Relative view uses the same colors for the same baseline ratio.
        mesh = ax.pcolormesh(x, y, values, shading="nearest", **colors)
        ax.plot(*baseline, marker="o", color="white", markeredgecolor="black",
                markersize=7, clip_on=False)
        ax.set(title=f"{period:g} h power (FFT bin {bin_period:.4g} h)",
               xlim=(x[0], x[-1]), ylim=(y[0], y[-1]),
               xlabel="LH desensitization steepness",
               ylabel="E2 to N feedback steepness")
        if not relative:
            fig.colorbar(mesh, ax=ax, label="FFT power |rFFT|² (no /N)")
    if relative:
        upper = np.any(powers > 8)
        bar = fig.colorbar(mesh, ax=list(axes.flat), ticks=2.**np.arange(-3, 4),
                           extend="both" if upper else "min", shrink=.85)
        bar.ax.set_yticklabels(["12.5%", "25%", "50%", "100% (baseline)", "200%", "400%", "800%"])
        bar.set_label("Power as % of its own baseline · logarithmic color scale")
        fig.suptitle("E2 FFT power relative to each period's baseline · one shared color scale\n"
                     "Blue = weaker · white = baseline · red = stronger · colorbar tips include values beyond the scale")
    else:
        fig.suptitle("E2 FFT power · 7-minute samples · white dot marks model baseline\n"
                     "Raw |rFFT|²; no mean subtraction or /N; nearest frequency bin; separate color scales")
    output = Path(path).with_name(Path(path).stem + ("_relative.png" if relative else ".png"))
    fig.savefig(output, dpi=160)
    print(f"Saved {output}")
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-show", action="store_true")
    parser.add_argument("--relative", action="store_true")
    args = parser.parse_args()
    plot_heatmaps(show=not args.no_show, relative=args.relative)
