"""Explore increasing maintained E2 inputs; not a gestational time-course model.

Run: python meeting14/pregnancy_e2_sweep.py
Uses the unchanged sinusoidal SCN, sleep, and follicular model parameters.
Observed human concentrations are TOTAL serum E2; model inputs are ADDED E2.
The model has no temperature output or preoptic estrogen-signaling equation.
Requires NumPy and Matplotlib. Saves three figures and numerical data here.
"""

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import FuncFormatter
import placental_e2_model as model

HERE = Path(__file__).resolve().parent
INPUTS = np.array([0, 10, 20, 30, 40, 50, 60, 75, 100, 200, 500, 2000, 10000, 20000])
PERIODS = np.array([1, 2, 4, 4.8, 6, 8, 12, 24])
BLUE, ORANGE, GRAY = "#2879b0", "#d17b22", "#929292"


def main():
    # Schock et al. 2016, Table 3: n=50, serum E2, ng/mL converted to pg/mL.
    # https://doi.org/10.1186/s12884-016-0937-5
    medians = np.array([2180, 9710, 20400])
    low = np.array([1160, 5330, 12800])
    high = np.array([3590, 15100, 32900])
    fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
    ax.errorbar([1, 2, 3], medians, yerr=[medians-low, high-medians],
                fmt="o", color=BLUE, capsize=9, markersize=9, lw=2)
    for i, value in enumerate(medians):
        ax.annotate(f"Median {value:,}", (i+1, value), xytext=(12, 0),
                    textcoords="offset points", va="center")
    ax.axhline(100, color=ORANGE, ls="--", label="Earlier experimental input: 100 pg/mL")
    ax.set(yscale="log", ylim=(60, 60000), xlim=(0.7, 3.65),
           ylabel="Measured total serum E2 (pg/mL; logarithmic scale)",
           title="Human pregnancy E2 reaches thousands to tens of thousands of pg/mL")
    ax.set_xticks([1, 2, 3], ["First trimester\nWeeks 10-12", "Second trimester\nWeeks 20-22", "Third trimester\nWeeks 35-37"])
    ax.set_yticks([100, 1000, 10000, 30000], ["100", "1,000", "10,000", "30,000"])
    ax.legend(loc="upper left")
    ax.grid(axis="y", alpha=0.2)
    fig.supxlabel("Schock et al. (2016), Table 3; n=50. Bars: 10th-90th percentiles, not clinical reference limits.\n"
                  "These measurements combine all E2 sources; they do not measure the placental contribution separately.", fontsize=10)
    fig.savefig(HERE / "pregnancy_e2_human_levels.png", dpi=180)
    plt.close(fig)
    np.savetxt(HERE / "pregnancy_e2_human_levels.csv",
               np.column_stack(([1, 2, 3], [10, 20, 35], [12, 22, 37], medians, low, high)),
               delimiter=",", comments="", header="trimester,week_start,week_end,median_pg_ml,p10_pg_ml,p90_pg_ml")

    # Same 08:00 window, 1.5-second solver step and seven-minute FFT sampling.
    first = round((model.WARMUP_H + 1) / model.STEP_H)
    hours = np.arange(0, 72, 7/60)
    sample_indices = first + np.arange(len(hours)) * 280
    display_indices = np.arange(first, round((model.WARMUP_H + 73)/model.STEP_H)+1, 40)
    display_hours = (display_indices-first) * model.STEP_H
    total, ovarian, n_values, lh_values, displays = [], [], [], [], []
    for dose in INPUTS:
        trace = model.simulate_endocrine(placental_e2=float(dose), output_h=73)
        for collection, key in [(total, "Etotal"), (ovarian, "E2"), (n_values, "N"), (lh_values, "LH")]:
            collection.append(trace[key][sample_indices])
        displays.append(trace["Etotal"][display_indices])
        print(f"Finished added E2 = {dose:g} pg/mL", flush=True)
    total, ovarian, n_values, lh_values, displays = map(np.array, [total, ovarian, n_values, lh_values, displays])
    assert total.shape == (len(INPUTS), 618)
    assert all(np.isfinite(x).all() for x in [total, ovarian, n_values, lh_values])
    np.testing.assert_allclose(total, ovarian + INPUTS[:, None])

    day_h, day_e2 = np.loadtxt(HERE.parent / "meeting13/data/licinio.csv", delimiter=",", skiprows=1, unpack=True)
    licinio = np.interp(hours, day_h, day_e2, period=24)
    licinio_display = np.interp(display_hours, day_h, day_e2, period=24)
    # Raw FFT, no detrending or normalization. Drop DC and Nyquist in spectra.
    power = abs(np.fft.rfft(total, axis=1))[:, 1:-1]**2
    licinio_power = abs(np.fft.rfft(licinio))[1:-1]**2
    fft_period = 1 / np.fft.rfftfreq(len(hours), d=7/60)[1:-1]
    band_power = np.array([power[:, abs(fft_period-p) <= 0.05*p].sum(axis=1) for p in PERIODS]).T
    ratios = band_power / band_power[0]
    np.savez_compressed(HERE / "pregnancy_e2_sweep.npz", inputs_pg_ml=INPUTS,
                        hours_from_0800=hours, total_e2=total, ovarian_e2=ovarian,
                        N=n_values, LH=lh_values, period_h=fft_period, power=power,
                        band_periods_h=PERIODS, band_power=band_power, power_ratio=ratios,
                        licinio_e2=licinio, licinio_power=licinio_power)
    summary = np.column_stack([INPUTS, total.mean(axis=1), np.ptp(ovarian, axis=1), n_values.mean(axis=1), lh_values.mean(axis=1), band_power, ratios])
    header = "added_e2_pg_ml,mean_total_e2_pg_ml,e2_peak_to_trough_pg_ml,mean_N,mean_LH,"
    header += ",".join(f"power_{p:g}h" for p in PERIODS) + ","
    header += ",".join(f"ratio_{p:g}h" for p in PERIODS)
    np.savetxt(HERE / "pregnancy_e2_sweep_summary.csv", summary, delimiter=",", header=header, comments="")

    # Center ONLY the displayed time series, so a large mean cannot hide rhythms.
    selected = [0, 30, 50, 100, 2000]
    licinio_bands = np.array([licinio_power[abs(fft_period-p) <= 0.05*p].sum() for p in PERIODS])
    positions = np.arange(len(PERIODS))
    bar_width = 0.25
    power_floor = 1e-6  # Display limit only; smaller values get downward markers.
    # Leave room above the tallest bar for its vertical label.
    power_ceiling = 1000 * 10 ** np.ceil(np.log10(max(band_power.max(), licinio_bands.max())))
    fig, axes = plt.subplots(len(selected), 2, figsize=(14, 14), layout="constrained")
    for row, dose in enumerate(selected):
        i = list(INPUTS).index(dose)
        ax = axes[row, 0]
        ax.plot(display_hours, licinio_display-licinio_display.mean(), color=GRAY, lw=1, label="Licinio (repeated day)")
        ax.plot(display_hours, displays[0]-displays[0].mean(), color=BLUE, lw=1, label="Original model")
        if dose > 0:
            ax.plot(display_hours, displays[i]-displays[i].mean(), color=ORANGE, lw=1.3, label="Added E2 experiment")
        for start in [15, 39, 63]:
            ax.axvspan(start, start+8, color="0.9", alpha=0.6, zorder=0)
        ax.set(xlim=(0, 72), ylim=(-30, 30), ylabel="E2 minus own mean\n(pg/mL)",
               title=f"Added E2: {dose:,} pg/mL | mean total: {total[i].mean():,.2f} pg/mL")
        ax.set_xticks(np.arange(0, 73, 12))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda h, _: f"{int(h+8)%24:02d}:00"))
        ax = axes[row, 1]
        groups = [(licinio_bands, GRAY, "Licinio (repeated day)", -bar_width),
                  (band_power[0], BLUE, "Original model", 0)]
        if dose > 0:
            groups.append((band_power[i], ORANGE, "Added E2 experiment", bar_width))
        for values, color, label, offset in groups:
            ax.bar(positions+offset, np.maximum(values-power_floor, 0),
                   bottom=power_floor, width=bar_width, color=color, label=label)
            below = values <= power_floor
            ax.scatter((positions+offset)[below], np.full(below.sum(), power_floor*1.7),
                       marker="v", s=22, color=color, zorder=3)
            for x, value in zip(positions+offset, values):
                number = "≤1e-6" if value <= power_floor else f"{value:.1e}".replace("e+0", "e").replace("e-0", "e-")
                ax.annotate(number, (x, max(value, power_floor*1.7)),
                            xytext=(0, 4), textcoords="offset points", rotation=90,
                            ha="center", va="bottom", fontsize=7)
        ax.set(yscale="log", ylim=(power_floor, power_ceiling),
               ylabel=r"Band $|\mathrm{FFT}|^2$ (log scale)", title="Same logarithmic power scale in every row")
        ax.set_xticks(positions, [f"{p:g}" for p in PERIODS])
        ax.grid(axis="y", alpha=0.2)
        ax.set_axisbelow(True)
    axes[1, 0].legend(fontsize=8, loc="lower left", ncol=3)
    axes[-1, 0].set_xlabel("Clock time over three days; shading = sleep")
    axes[-1, 1].set_xlabel("Rhythm period (hours); bars sum bins within +/-5%")
    fig.suptitle("Increasing sustained E2 can first reshape, then suppress E2 rhythms", fontsize=19)
    fig.supxlabel("Independent fixed-input experiments, not successive pregnancy stages. Time traces centered for display only.\n"
                  "FFT: 618 raw samples every 7 min; DC/Nyquist omitted. Downward markers: power <= 1e-6 display limit.\n"
                  "Bars use the same period bands as the heatmap. Temperature is not modeled.", fontsize=10)
    fig.savefig(HERE / "pregnancy_e2_traces_spectra.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(14, 9), height_ratios=[1.8, 1], layout="constrained")
    # Color floor is only for plotting: raw near-zero powers remain in the CSV.
    mesh = axes[0].imshow(np.maximum(ratios.T, 1e-6), aspect="auto", origin="lower",
                          cmap="RdBu_r", norm=LogNorm(vmin=1e-6, vmax=10))
    axes[0].set_xticks(range(len(INPUTS)), [f"{x:,}" for x in INPUTS], rotation=40)
    axes[0].set_yticks(range(len(PERIODS)), [f"{x:g} h" for x in PERIODS])
    axes[0].set(xlabel="Added maintained E2 (pg/mL; columns are discrete experiments)",
                title="Band power relative to original model (1x); each band spans target period +/-5%")
    cb = fig.colorbar(mesh, ax=axes[0], ticks=[1e-6, 1e-4, 1e-2, 1, 10], extend="min")
    cb.ax.set_yticklabels(["<=0.000001x", "0.0001x", "0.01x", "1x", "10x"])
    ax = axes[1]
    ax.plot(INPUTS, np.ptp(ovarian, axis=1), "o-", color=ORANGE)
    ax.set(xscale="symlog", xlabel="Added maintained E2 (pg/mL; linear near zero, logarithmic above)",
           ylabel="E2 peak-to-trough (pg/mL)", title="Absolute oscillation size; independent of the added constant offset")
    ax.set_xticks([0, 10, 30, 100, 1000, 10000, 20000], ["0", "10", "30", "100", "1,000", "10,000", "20,000"])
    ax.grid(alpha=0.2)
    fig.suptitle("E2 rhythm suppression occurs below human pregnancy concentration scales in this model", fontsize=17)
    fig.supxlabel("Human serum E2 combines sources; added inputs of 2,000 / 10,000 / 20,000 only explore comparable concentration scales.\n"
                  "Follicular parameters retained. No gestational timing, temperature model, or fit to mouse pregnancy data.", fontsize=10)
    fig.savefig(HERE / "pregnancy_e2_rhythm_heatmap.png", dpi=180)
    plt.close(fig)
    print("Saved three figures, source table, sweep data and summary.", flush=True)


if __name__ == "__main__":
    main()
