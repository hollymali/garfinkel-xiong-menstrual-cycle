"""Plot the saved sweep without running the model again.

Run: python meeting13/code/plot_fft_heatmaps.py --data DATA.npz --relative --no-show
Use --relative for baseline-relative power; --raw selects absolute power.
Reads saved joint-sweep data and saves the matching PNG beside it.
"""

from common_paths import DATA, FIGURES
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

DATA_FILE = DATA / "lh_amplitude_joint_heatmaps.npz"


def plot_heatmaps(path=DATA_FILE, show=True, relative=False):
    with np.load(path, allow_pickle=False) as data:
        x_key = str(data["x_axis_values_key"]) if "x_axis_values_key" in data else "lh_steepness"
        y_key = (str(data["y_axis_values_key"]) if "y_axis_values_key" in data else
                 "central_hill_exponent" if "central_hill_exponent" in data else "e2_n_steepness")
        x, y = data[x_key], data[y_key]
        x_label = str(data["x_label"]) if "x_label" in data else "LH desensitization steepness"
        y_label = (str(data["y_label"]) if "y_label" in data else
                   "Shared central Hill exponent n" if y_key == "central_hill_exponent"
                   else "E2 to N feedback steepness")
        scope = (str(data["plot_scope"]) if "plot_scope" in data else
                 "shared n changes E2 feedback, pulse timing and amplitude"
                 if y_key == "central_hill_exponent" else "E2-to-N feedback-only sweep")
        powers, periods = data["power"], data["periods_h"]
        actual = data["actual_periods_h"] if "actual_periods_h" in data else periods
        baseline = data["baseline_xy"]
        baseline_power = data["baseline_power"]
        half_widths = np.broadcast_to(data["band_half_width_h"] if "band_half_width_h" in data else 0., periods.shape)
        fraction = float(data["band_fraction"]) if "band_fraction" in data else 0.
        counts = data["bin_counts"] if "bin_counts" in data else np.ones(len(periods), dtype=int)
    if np.any(baseline_power <= 0):
        raise ValueError("Baseline-relative ranges require positive baseline power.")
    ratios = powers / baseline_power[:, None, None]
    if relative:
        powers = ratios
    is_band = np.any(half_widths > 0)
    name = (f"E2 FFT band power (±{100*fraction:g}% of period)" if fraction else
            f"E2 FFT band power (±{60*half_widths[0]:g} min)" if is_band else "E2 FFT power")
    colors = dict(cmap="RdBu_r", norm=LogNorm(vmin=1/8, vmax=8)) if relative else dict(cmap="viridis", vmin=0)
    columns = 3
    rows = (len(periods) + columns - 1) // columns
    fig, axes = plt.subplots(rows, columns, figsize=(18, 4.5*rows), constrained_layout=True)
    for ax, period, bin_period, count, values, ratio, half_width in zip(axes.flat, periods, actual, counts, powers, ratios, half_widths):
        # Relative view uses the same colors for the same baseline ratio.
        mesh = ax.pcolormesh(x, y, values, shading="nearest", **colors)
        ax.plot(*baseline, marker="o", color="white", markeredgecolor="black",
                markersize=7, clip_on=False)
        if fraction:
            title = f"{period:g} h: {period-half_width:g}–{period+half_width:g} h ({count} FFT {'bin' if count == 1 else 'bins'})"
        else:
            title = (f"{period:g} h ± {60*half_width:g} min ({count} FFT "
                     f"{'bin' if count == 1 else 'bins'})") if half_width else f"{period:g} h power (FFT bin {bin_period:.4g} h)"
        title += f"\nRange: {ratio.min():.3g}–{ratio.max():.3g}× baseline"
        ax.set(title=title,
               xlim=(x[0], x[-1]), ylim=(y[0], y[-1]),
               xlabel=x_label, ylabel=y_label)
        if not relative:
            fig.colorbar(mesh, ax=ax, label="Summed FFT power |rFFT|² (no /N)" if half_width else "FFT power |rFFT|² (no /N)")
    if relative:
        upper = np.any(powers > 8)
        bar = fig.colorbar(mesh, ax=list(axes.flat), ticks=2.**np.arange(-3, 4),
                           extend="both" if upper else "min", shrink=.85)
        bar.ax.set_yticklabels(["12.5%", "25%", "50%", "100% (baseline)", "200%", "400%", "800%"])
        bar.minorticks_off()
        bar.set_label("Power as % of its own baseline · logarithmic color scale")
        fig.suptitle(f"{name} · {scope}\n"
                     "Blue = weaker · white = baseline · red = stronger · colorbar tips include values beyond the scale")
    else:
        method = "sum within period windows" if is_band else "nearest frequency bin"
        fig.suptitle(f"{name} · {scope} · white dot marks baseline\n"
                     f"Raw |rFFT|²; no mean subtraction or /N; {method}; separate color scales")
    output_folder = FIGURES if Path(path).resolve().parent == DATA.resolve() else Path(path).parent
    output = output_folder / (Path(path).stem + ("_relative.png" if relative else ".png"))
    fig.savefig(output, dpi=160)
    print(f"Saved {output}")
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA_FILE)
    parser.add_argument("--no-show", action="store_true")
    scale = parser.add_mutually_exclusive_group()
    scale.add_argument("--relative", action="store_true")
    scale.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    plot_heatmaps(args.data, show=not args.no_show, relative=args.relative)
