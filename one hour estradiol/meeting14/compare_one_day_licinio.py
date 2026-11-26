"""One unrepeated Licinio day versus one default-model day.

Run: python meeting14/compare_one_day_licinio.py
Saves the figure, sampled traces, individual FFT bins, and band powers here.
"""
from pathlib import Path
from rhythm_power import MODEL as reference_solver
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def main():
    # 1. Read the digitized samples directly: no repetition or interpolation.
    hours, licinio = np.loadtxt(HERE.parent / "meeting13/data/licinio.csv",
                               delimiter=",", skiprows=1, unpack=True)
    step = 7 / 60
    count = len(hours)
    assert count == 206 and np.allclose(hours, np.arange(count) * step)

    # 2. Run the default model, then sample every 280th 1.5-second value.
    trace = reference_solver.simulate_retained(reference_solver.REFERENCE, warm=96., output=25.)
    first = round(1 / reference_solver.STEP_H)  # 08:00, one hour after warmup.
    stride = round(step / reference_solver.STEP_H)
    modeled = trace["E2"][first::stride][:count]
    samples = np.array([licinio, modeled])
    assert samples.shape == (2, count) and np.isfinite(samples).all()

    # 3. Same raw FFT squared as our other plots. No detrending, taper,
    # zero padding, mean subtraction, or division by sample count.
    power = np.abs(np.fft.rfft(samples, axis=1)) ** 2
    frequency = np.fft.rfftfreq(count, d=step)
    period = np.r_[np.inf, 1 / frequency[1:]]
    # Exclude DC, the ~24 h bin, and Nyquist from the plotted comparison.
    shown = np.arange(2, len(frequency) - 1)

    np.savetxt(HERE / "one_day_licinio_samples.csv",
               np.column_stack([hours, (hours + 8) % 24, samples.T]),
               delimiter=",", comments="",
               header="hours_from_0800,clock_hour,licinio_e2_pg_ml,default_model_e2_pg_ml")
    np.savetxt(HERE / "one_day_licinio_fft.csv",
               np.column_stack([frequency, period, power.T]), delimiter=",", comments="",
               header="frequency_per_h,period_h,licinio_raw_fft_squared,model_raw_fft_squared")

    # Report +/-5% bands as in the other Meeting 14 experiments.
    targets = np.array([1., 2., 4., 8., 12.])
    bands = (period >= .95 * targets[:, None]) & (period <= 1.05 * targets[:, None])
    band_power = np.array([power[:, band].sum(axis=1) for band in bands])
    np.savetxt(HERE / "one_day_licinio_band_power.csv",
               np.column_stack([targets, bands.sum(axis=1), band_power,
                                band_power[:, 1] / band_power[:, 0]]),
               delimiter=",", comments="",
               header="target_period_h,bin_count,licinio_raw_fft_squared,model_raw_fft_squared,model_over_licinio")

    # 4. Show the day and the same spectrum zooms used in our earlier figures.
    fig, axes = plt.subplot_mosaic(
        [["time", "time"], ["full", "full"], ["1 h", "2 h"], ["4-6 h", "8-12 h"]],
        figsize=(12, 12), height_ratios=[1.2, 1.1, 1, 1], layout="constrained")
    fig.suptitle("One-day E2 power comparison\nLicinio (unrepeated) and the default model",
                 fontsize=19, fontweight="bold")
    colors = ["#b45c25", "#156ba5"]
    labels = ["Licinio: one digitized day", "Default model: one day"]
    ax = axes["time"]
    for values, color, label in zip(samples, colors, labels):
        ax.plot(hours, values, color=color, lw=1.5, label=label)
    ax.axvspan(15, 23, color="0.9", zorder=0)
    ticks = np.arange(0, 25, 4)
    ax.set_xticks(ticks, [f"{(h + 8) % 24:02d}:00" for h in ticks])
    ax.set(xlim=(0, 24), ylabel="E2 (pg/mL)", xlabel="Clock time (starting at 08:00)",
           title="The 206 samples used in each FFT; shading = model sleep, 23:00-07:00")
    ax.legend(fontsize=10, ncol=2)

    windows = {"full": (.5, 12.4), "1 h": (.9, 1.45), "2 h": (1.65, 2.3),
               "4-6 h": (3.5, 6.5), "8-12 h": (7, 13)}
    for name, (low, high) in windows.items():
        ax = axes[name]
        bins = shown[(period[shown] >= low) & (period[shown] <= high)]
        bins = bins[np.argsort(period[bins])]
        for values, color, label in zip(power, colors, labels):
            ax.plot(period[bins], values[bins], "o-", color=color, lw=1.3,
                    markersize=5, label=label)
        ax.set(xlim=(low, high), ylim=(0, None), xlabel="Period (hours)",
               ylabel=r"Raw $|\mathrm{FFT}|^2$",
               title="Spectrum (24 h bin omitted)" if name == "full" else f"Zoom: {name}")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        ax.grid(alpha=.2)
    axes["full"].set_xscale("log")
    axes["full"].set_xticks([.5, 1, 2, 4, 8, 12], ["0.5", "1", "2", "4", "8", "12"])
    axes["full"].legend(fontsize=9)
    fig.supxlabel(
        f"206 samples every 7 min; FFT window N x dt = {count * step:.4f} h; no detrending or normalization.\n"
        "Dots are actual FFT bins; lines only connect them. The 12 h bin spans about two cycles.\n"
        "Raw power depends on record length: do not directly compare heights with the three-day plots.",
        fontsize=10)
    fig.savefig(HERE / "one_day_licinio_power.png", dpi=220)
    plt.close(fig)
    print("Saved one_day_licinio_power.png and three CSVs.")
    print("Target h | Licinio FFT^2 | Model FFT^2 | Model/Licinio")
    for target, (observed, predicted) in zip(targets, band_power):
        print(f"{target:8g} | {observed:13.3f} | {predicted:11.3f} | {predicted / observed:.3f}")


if __name__ == "__main__":
    main()
