"""Run: python meeting14/steepness_individual_heatmaps.py

Two one-parameter sweeps, 1-5 in 0.05 steps; all other settings stay default.
Add --reuse to redraw the saved data. Requires NumPy and Matplotlib.
"""

import sys
import json
import numpy as np
from concurrent.futures import ThreadPoolExecutor
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import PercentFormatter
from rhythm_power import (HERE, MODEL, LH, AMPLITUDE, DEFAULT_LH, DEFAULT_N,
                          PERIODS, sample_pair, measure, save, table)


def main():
    MODEL.cached_runner()  # Build the existing fast solver once before the loop.
    baseline, _ = measure(sample_pair((DEFAULT_LH, DEFAULT_N)))
    cases = [
        ("lh_desensitization_rhythm_heatmap", LH, DEFAULT_LH,
         "LH desensitization steepness", [(x, DEFAULT_N) for x in LH]),
        ("n_amplitude_rhythm_heatmap", AMPLITUDE, DEFAULT_N,
         "N\u2192GnRH pulse amplitude steepness", [(DEFAULT_LH, y) for y in AMPLITUDE]),
    ]
    for name, values, default, label, pairs in cases:
        if "--reuse" in sys.argv:
            with np.load(HERE / (name + ".npz")) as data:
                np.testing.assert_array_equal(data["steepness"], values)
                assert str(data["baseline_parameters"]) == json.dumps(MODEL.REFERENCE)
                samples = data["e2_samples"]
        else:
            # Independent simulations can run concurrently; their order is preserved.
            with ThreadPoolExecutor(max_workers=8) as pool:
                samples = np.array(list(pool.map(sample_pair, pairs)))
        power, share = measure(samples)
        fold = power / baseline
        save(name, samples, power, baseline, steepness=values)
        table(name, [values], power, baseline, ["steepness"])

        fig, (ax, share_ax) = plt.subplots(2, 1, figsize=(12, 8.5),
                                         gridspec_kw={"height_ratios": [3, 1]}, layout="constrained")
        mesh = ax.pcolormesh(values, np.arange(6), fold.T, shading="nearest",
                             cmap="RdBu_r", norm=TwoSlopeNorm(vmin=.5, vcenter=1, vmax=3))
        ax.set_yticks(range(6), [f"{p:g} h ({row.min():.2g}\u2013{row.max():.2g}\u00d7)"
                                for p, row in zip(PERIODS, fold.T)])
        ax.set(ylim=(5.5, -.5), xlabel=label, ylabel="E2 rhythm (range vs default)")
        for boundary in np.arange(.5, 5.5):
            ax.axhline(boundary, color="gray", lw=.5)
        fig.colorbar(mesh, ax=ax, extend="both", label="Band power / default band power",
                     ticks=[.5, .75, 1, 1.5, 2, 2.5, 3])
        share_ax.plot(values, share, color="#9a5429", lw=1.6)
        share_ax.set(xlabel=label, ylabel="24 h share of\noscillatory power")
        share_ax.yaxis.set_major_formatter(PercentFormatter())
        share_ax.grid(axis="y", alpha=.2)
        for panel in (ax, share_ax):
            panel.set_xlim(.975, 5.025)
            panel.set_xticks(np.arange(1, 5.01, .25))
            panel.axvline(default, ls="--", color="#444444", lw=1)
        fig.suptitle(f"E2 rhythm power vs {label}\n"
                     f"0.05 steps; dashed line = default {default:g}; all other parameters fixed", fontsize=16)
        share_ax.set_title("Sinusoidal SCN; 3 days from 08:00; 7-minute samples; raw |FFT|\u00b2 in \u00b15% bands",
                           fontsize=10, pad=14)
        fig.savefig(HERE / (name + ".png"), dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved {name}: {len(values)} simulations", flush=True)


if __name__ == "__main__":
    main()
