"""Plot constant-SCN E2, the default model, and Licinio with explorer FFT panels.

Run: python meeting14/compare_constant_scn_licinio.py
SCN is fixed at its default mean (156); sleep modulation remains active.
Requires NumPy and Matplotlib. Saves the figure and data beside this file.
"""

from pathlib import Path
import rhythm_knockout_model as model
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE = Path(__file__).resolve().parent
SCN_MEAN = (model.REFERENCE["scn_min"] + model.REFERENCE["scn_max"]) / 2
WINDOWS = {"full": (0.5, 36), "1 h": (0.9, 1.45), "2 h": (1.65, 2.3),
           "4-6 h": (3.5, 6.5), "8-12 h": (7, 13)}


START_H = model.INITIAL_CLOCK_H + model.WARMUP_H + 1  # Licinio starts at 08:00.


def main():
    trace = model.simulate_endocrine(output_h=73,
                **dict(model.REFERENCE, scn_min=SCN_MEAN, scn_max=SCN_MEAN))
    print("Finished constant SCN", flush=True)
    default_trace = model.simulate_endocrine(output_h=73, **model.REFERENCE)
    print("Finished default sinusoidal SCN", flush=True)
    first = round((START_H - model.INITIAL_CLOCK_H) / model.STEP_H)
    hours = np.arange(0, 72, 7 / 60)
    e2 = trace["E2"][first::280][:len(hours)]
    default_e2 = default_trace["E2"][first::280][:len(hours)]
    day_hours, day_e2 = np.loadtxt(HERE.parent / "meeting13/data/licinio.csv",
                                  delimiter=",", skiprows=1, unpack=True)
    licinio = np.interp(hours, day_hours, day_e2, period=24)
    assert len(e2) == len(default_e2) == len(licinio) == 618
    assert np.isfinite([e2, licinio, default_e2]).all()

    # Same raw |rFFT|^2 as the explorer; omit DC and Nyquist from the plots.
    power = np.abs(np.fft.rfft([e2, licinio, default_e2], axis=1)[:, 1:-1])**2
    period = 1 / np.fft.rfftfreq(len(hours), d=7 / 60)[1:-1]
    np.savez_compressed(HERE / "constant_scn_licinio.npz", hours_from_0800=hours,
                        model_e2=e2, licinio_e2=licinio, period_h=period,
                        model_power=power[0], licinio_power=power[1], constant_scn=SCN_MEAN,
                        default_e2=default_e2, default_power=power[2])
    np.savetxt(HERE / "constant_scn_licinio_samples.csv",
               np.column_stack([hours, e2, licinio, default_e2]), delimiter=",", comments="",
               header="hours_from_0800,constant_scn_e2_pg_ml,licinio_e2_pg_ml,default_e2_pg_ml")
    np.savetxt(HERE / "constant_scn_licinio_fft.csv",
               np.column_stack([period, power.T]), delimiter=",", comments="",
               header="period_h,constant_scn_raw_fft_power,licinio_raw_fft_power,default_raw_fft_power")

    fig, axes = plt.subplot_mosaic(
        [["time", "time"], ["full", "full"], ["1 h", "2 h"], ["4-6 h", "8-12 h"]],
        figsize=(14, 12), height_ratios=[1.5, 1.1, 1, 1], layout="constrained")
    fig.suptitle(f"Constant SCN = {SCN_MEAN:g}, default model, and Licinio\n"
                 "E2 time series and rhythm power; sleep modulation retained",
                 fontsize=19, fontweight="bold")
    orange, gray, blue = "#d17b22", "0.60", "#2879b0"
    ax = axes["time"]
    background = np.unique(np.r_[0., 72., *[day_hours + 24 * day for day in range(3)]])
    background = background[(background >= 0) & (background <= 72)]
    ax.plot(background, np.interp(background, day_hours, day_e2, period=24),
            color=gray, lw=1.8, label="Licinio: digitized day repeated")
    # Display at one-minute spacing; FFT still uses raw seven-minute samples.
    display = np.unique(np.r_[np.arange(first, len(trace["E2"]), 40), len(trace["E2"]) - 1])
    ax.plot(trace["time_h"][display] - START_H, trace["E2"][display],
            color=orange, lw=1.4, label=f"Model: constant SCN = {SCN_MEAN:g}")
    ax.plot(default_trace["time_h"][display] - START_H,
            default_trace["E2"][display], color=blue, lw=1.4,
            label="Default model: sinusoidal SCN")
    for start in (15, 39, 63):
        ax.axvspan(start, start + 8, color="0.9", alpha=0.6, zorder=0)
    ax.set(xlim=(0, 72), ylim=(0, max(60, trace["E2"][display].max() * 1.15,
                                    default_trace["E2"][display].max() * 1.15, day_e2.max() * 1.15)),
           ylabel="E2 (pg/mL)", xlabel="Clock time (three days starting at 08:00)",
           title="Time series; shading = sleep 23:00-07:00")
    ax.set_xticks(np.arange(0, 73, 6))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda h, _: f"{int(h + 8) % 24:02d}:00"))
    ax.legend(loc="upper right", fontsize=9, ncol=3)

    for name, (low, high) in WINDOWS.items():
        ax = axes[name]
        keep = (period >= low) & (period <= high)
        ax.plot(period[keep], power[1, keep], color=gray, lw=1.8, label="Licinio")
        ax.plot(period[keep], power[0, keep], ".-", color=orange, lw=1.3,
                markersize=4, label="Constant SCN model")
        ax.plot(period[keep], power[2, keep], ".-", color=blue, lw=1.3,
                markersize=4, label="Default sinusoidal model")
        ax.set(xlim=(low, high), ylim=(0, None), xlabel="Period (hours)",
               ylabel=r"Raw $|\mathrm{FFT}|^2$",
               title="Full spectrum" if name == "full" else f"Zoom: {name}")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        ax.grid(alpha=0.2)
    axes["full"].set_xscale("log")
    ticks = [0.5, 1, 2, 4, 8, 12, 24, 36]
    axes["full"].set_xticks(ticks, labels=[str(t) for t in ticks])
    axes["full"].legend(fontsize=10)
    fig.supxlabel("FFT: 618 samples every 7 min from 08:00; no detrending or normalization. "
                  "Licinio: periodic interpolation of the digitized day.", fontsize=10)
    fig.savefig(HERE / "constant_scn_licinio_comparison.png", dpi=180)
    plt.close(fig)
    print("Saved constant_scn_licinio_comparison.png and data in", HERE)


if __name__ == "__main__":
    main()
