"""Check timestep, warmup and FFT-window sensitivity in the patchy region.

Run this file; add --reuse to redraw its saved simulations.
The original heatmaps and model are left untouched.
"""

import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from rhythm_power import HERE, MODEL, DEFAULT_N, PERIODS, measure

NAME = "amplitude_graininess_check"
AMPLITUDES = np.round(np.arange(3.70, 4.701, .05), 8)
VALUES = np.r_[DEFAULT_N, AMPLITUDES]  # Also check the default as a control.
# (Euler timestep in seconds, warmup in hours, retained output in hours)
RUNS = [(1.5, 96, 73), (.75, 96, 73), (.375, 96, 73),
        (.375, 168, 73), (.375, 336, 145)]
LABELS = ["1.5 s; 4 d warmup", "0.75 s; 4 d warmup", "0.375 s; 4 d warmup",
          "0.375 s; 7 d warmup", "0.375 s; 14 d warmup",
          "14 d warmup + 1 d window shift", "14 d warmup + 3 d window shift"]


def simulate(job):
    amplitude, seconds, warm, output = job
    parameters = dict(MODEL.REFERENCE, n_amplitude_exponent=float(amplitude))
    trace = MODEL.simulate_retained(parameters, seconds=seconds, warm=warm, output=output)
    shifts = [0, 24, 72] if warm == 336 else [0]
    samples = []
    for shift in shifts:
        first = round((1 + shift) * 3600 / seconds)  # Always start at 08:00.
        stride = round(420 / seconds)  # Exact 7-minute sampling, no interpolation.
        sample = trace["E2"][first::stride][:618].copy()
        assert sample.shape == (618,) and np.isfinite(sample).all()
        samples.append(sample)
    return np.array(samples)


def main():
    if "--reuse" in sys.argv:
        with np.load(HERE / (NAME + ".npz")) as data:
            np.testing.assert_array_equal(data["amplitude"], VALUES)
            samples = data["samples"]
    else:
        MODEL.cached_runner()
        blocks = []
        with ThreadPoolExecutor(max_workers=6) as pool:
            for seconds, warm, output in RUNS:
                jobs = [(a, seconds, warm, output) for a in VALUES]
                block = np.array(list(pool.map(simulate, jobs))).transpose(1, 0, 2)
                blocks.append(block)
                print(f"Finished {seconds:g} s timestep, {warm:g} h warmup", flush=True)
        samples = np.concatenate(blocks)
    power, _ = measure(samples)
    with np.load(HERE / "n_amplitude_rhythm_heatmap.npz") as old:
        indices = [np.flatnonzero(np.isclose(old["steepness"], a))[0] for a in VALUES]
        np.testing.assert_array_equal(samples[0], old["e2_samples"][indices])
        baseline = old["baseline_power"]
    np.savez_compressed(HERE / (NAME + ".npz"), amplitude=VALUES, samples=samples,
                        power=power, labels=LABELS, periods_h=PERIODS,
                        baseline_power=baseline, runs=RUNS)
    rows = [[c, a, p, power[c, i, b]] for c in range(7) for i, a in enumerate(VALUES)
            for b, p in enumerate(PERIODS)]
    np.savetxt(HERE / (NAME + ".csv"), rows, delimiter=",", comments="",
               header="condition_index,amplitude_steepness,period_h,raw_band_power")

    # Each panel shows one rhythm, with the same scale across all conditions.
    fig, axes = plt.subplots(3, 2, figsize=(17, 12), layout="constrained")
    for b, (ax, period) in enumerate(zip(axes.flat, PERIODS)):
        mesh = ax.pcolormesh(AMPLITUDES, np.arange(7), power[:, 1:, b] / baseline[b],
                             shading="nearest", cmap="RdBu_r", norm=LogNorm(1/8, 8))
        ax.set_yticks(range(7), LABELS, fontsize=8)
        ax.set(title=f"{period:g} h rhythm", xlabel="N\u2192GnRH amplitude steepness",
               ylim=(6.5, -.5))
        for boundary in np.arange(.5, 6.5):
            ax.axhline(boundary, color="gray", lw=.5)
    bar = fig.colorbar(mesh, ax=axes, extend="both", shrink=.85, ticks=2.**np.arange(-3,4))
    bar.set_ticklabels(["0.125\u00d7", "0.25\u00d7", "0.5\u00d7", "1\u00d7", "2\u00d7", "4\u00d7", "8\u00d7"])
    bar.minorticks_off()
    bar.set_label("Power / original default power (log scale)")
    fig.suptitle("Does the patchiness survive timestep, warmup and window changes?\n"
                 "LH steepness = 5; all windows: 618 samples, every 7 min, starting 08:00; same FFT bands",
                 fontsize=15)
    fig.savefig(HERE / (NAME + ".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Unclipped curves reveal changes hidden by heatmap color saturation.
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), layout="constrained")
    for b, (ax, period) in enumerate(zip(axes.flat, PERIODS)):
        for c in range(3):
            ax.plot(AMPLITUDES, power[c, 1:, b] / baseline[b], ".-", label=LABELS[c])
        ax.set(title=f"{period:g} h rhythm", xlabel="Amplitude steepness",
               ylabel="Power / original default", yscale="log")
        ax.grid(alpha=.2)
    axes[0, 0].legend(fontsize=8)
    fig.suptitle("Timestep convergence: same initial state, warmup and FFT window", fontsize=16)
    fig.savefig(HERE / (NAME + "_timesteps.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Report |log2(new/old)|: 0 = unchanged; 1 = a twofold change either way.
    comparisons = [(0,1,"1.5 to 0.75 s"), (1,2,"0.75 to 0.375 s"),
                   (2,3,"4 to 7 d warmup"), (3,4,"7 to 14 d warmup"),
                   (4,5,"Window shift +1 d"), (4,6,"Window shift +3 d")]
    report = ["# Amplitude graininess diagnostic", "",
              "21 settings from 3.70 to 4.70 (step 0.05), plus default 2.36 as a control.",
              "All other parameters are default, including LH steepness 5.",
              "The original-condition samples reproduce the saved individual sweep exactly.", "",
              "Changes below are median absolute log2 power ratios across the 21 patch settings.",
              "0 means unchanged; 1 means a twofold change. Small starting powers can give large ratios.", "",
              "| Comparison | " + " | ".join(f"{p:g} h" for p in PERIODS) + " |",
              "|---|" + "---|" * 6]
    for before, after, label in comparisons:
        change = np.abs(np.log2(power[after] / power[before]))
        report.append("| " + label + " | " + " | ".join(f"{v:.3f}" for v in np.median(change[1:], axis=0)) + " |")
        print(label, "patch median log2:", np.round(np.median(change[1:],axis=0),3),
              "control:", np.round(change[0],3), flush=True)
    (HERE / (NAME + ".md")).write_text("\n".join(report) + "\n", encoding="utf-8")
    print("Saved diagnostic figures, samples, CSV and report.", flush=True)


if __name__ == "__main__":
    main()
