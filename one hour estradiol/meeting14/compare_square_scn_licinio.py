"""Square-wave and original sinusoidal models versus Licinio.

Run this file to save the figure and the exact samples/powers beside it.
Requires NumPy and Matplotlib. Change SCN_MIN below to try another minimum.
"""

from pathlib import Path
import rhythm_knockout_model as cosine_model
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import MODEL


HERE = Path(__file__).resolve().parent
SCN_MIN = 35
WINDOWS = {"full": (0.5, 36), "1 h": (0.9, 1.45), "2 h": (1.65, 2.3),
           "4-6 h": (3.5, 6.5), "8-12 h": (7, 13)}


START_H = MODEL.INITIAL_CLOCK_H + MODEL.WARMUP_H + 1  # Licinio starts at 08:00.


def main():
    # Include the hour between the end of warmup and the 08:00 window.
    parameters = dict(MODEL.REFERENCE, scn_min=SCN_MIN)
    trace = MODEL.simulate_endocrine(output_h=73, **parameters)
    # The sinusoidal baseline retains its 23:48 peak.
    sinusoidal = cosine_model.simulate_endocrine(output_h=73, **cosine_model.REFERENCE)
    np.testing.assert_array_equal(trace["time_h"], sinusoidal["time_h"])
    hours = np.arange(0, 72, 7 / 60)
    first = round((START_H - MODEL.INITIAL_CLOCK_H) / MODEL.STEP_H)
    samples = trace["E2"][first::280][:len(hours)]
    lh_samples = trace["LH"][first::280][:len(hours)]
    sinusoidal_e2 = sinusoidal["E2"][first::280][:len(hours)]
    sinusoidal_lh = sinusoidal["LH"][first::280][:len(hours)]
    day_hours, day_e2 = np.loadtxt(HERE.parent / "meeting13/data/licinio.csv",
                                  delimiter=",", skiprows=1, unpack=True)
    # Same periodic interpolation of the digitized day as the live explorer.
    licinio = np.interp(hours, day_hours, day_e2, period=24)
    assert len(samples) == len(licinio) == 618
    assert np.isfinite(samples).all()

    # Same raw FFT as the explorer: no detrending, mean subtraction, or /N.
    # Omit DC and the final Nyquist bin from the spectrum plots.
    model_power = np.abs(np.fft.rfft(samples)[1:-1])**2
    licinio_power = np.abs(np.fft.rfft(licinio)[1:-1])**2
    sinusoidal_power = np.abs(np.fft.rfft(sinusoidal_e2)[1:-1])**2
    frequency = np.fft.rfftfreq(len(hours), d=7 / 60)[1:-1]
    period = 1 / frequency
    np.savez_compressed(HERE / "square_scn_licinio.npz", hours_from_0800=hours,
                        model_e2=samples, model_lh=lh_samples, licinio_e2=licinio, period_h=period,
                        model_power=model_power, licinio_power=licinio_power,
                        sinusoidal_e2=sinusoidal_e2, sinusoidal_lh=sinusoidal_lh,
                        sinusoidal_power=sinusoidal_power,
                        sinusoidal_scn_phase=cosine_model.REFERENCE["scn_phase"],
                        scn_min=SCN_MIN, scn_max=parameters["scn_max"],
                        scn_phase=parameters["scn_phase"])
    np.savetxt(HERE / "square_scn_licinio_samples.csv",
               np.column_stack([hours, samples, licinio, lh_samples, sinusoidal_e2, sinusoidal_lh]), delimiter=",", comments="",
               header="hours_from_0800,square_scn_e2_pg_ml,licinio_e2_pg_ml,square_scn_lh_iu_l,sinusoidal_e2_pg_ml,sinusoidal_lh_iu_l")
    np.savetxt(HERE / "square_scn_licinio_fft.csv",
               np.column_stack([period, model_power, licinio_power, sinusoidal_power]), delimiter=",", comments="",
               header="period_h,square_scn_raw_fft_power,licinio_raw_fft_power,sinusoidal_raw_fft_power")

    fig, axes = plt.subplot_mosaic(
        [["time", "time"], ["lh", "lh"], ["scn", "scn"], ["full", "full"], ["1 h", "2 h"], ["4-6 h", "8-12 h"]],
        figsize=(14, 15.5), height_ratios=[1.5, 1, 0.4, 1.1, 1, 1], layout="constrained")
    fig.suptitle("Square-wave and sinusoidal SCN models versus Licinio", fontsize=20, fontweight="bold")
    red, blue, gray = "#b63838", "#266c9b", "0.65"
    # Keep the digitized trace's own points for its time-series background.
    background_hours = np.unique(np.r_[0., 72., *[day_hours + 24 * day for day in range(3)]])
    background_hours = background_hours[(background_hours >= 0) & (background_hours <= 72)]
    ax = axes["time"]
    ax.plot(background_hours, np.interp(background_hours, day_hours, day_e2, period=24),
            color=gray, lw=2, label="Licinio: digitized day repeated", zorder=2)
    # One-minute display points; FFT above still uses every 280th raw solver value.
    display = np.unique(np.r_[np.arange(first, len(trace["E2"]), 40), len(trace["E2"]) - 1])
    display_hours = trace["time_h"][display] - START_H
    ax.plot(display_hours, trace["E2"][display], color=red, lw=1.2,
            label=f"Square SCN: min {SCN_MIN}, max {parameters['scn_max']}", zorder=3)
    ax.plot(display_hours, sinusoidal["E2"][display], color=blue, lw=1.2,
            label="Original sinusoidal default", zorder=3)
    for start in (15, 39, 63):
        ax.axvspan(start, start + 8, color="0.9", alpha=0.6, zorder=0)
    ax.set(xlim=(0, 72), ylim=(0, max(60, trace["E2"][first:].max() * 1.05, sinusoidal["E2"][first:].max() * 1.05)),
           ylabel="E2 (pg/mL)", title="Three days after warmup; shading = sleep 23:00–07:00")
    ax.legend(loc="upper right", fontsize=9, ncol=3)
    ax.set_xticks(np.arange(0, 73, 6))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda h, _: f"{int(h + 8) % 24:02d}:00"))
    ax.set_xlabel("Clock time (starts at 08:00; repeats daily)")
    lh_ax = axes["lh"]
    lh_ax.sharex(axes["time"])
    lh_ax.plot(display_hours, trace["LH"][display], color=red, lw=1.2,
               label="Square-wave model LH")
    lh_ax.plot(display_hours, sinusoidal["LH"][display], color=blue, lw=1.2,
               label="Sinusoidal default LH")
    for start in (15, 39, 63):
        lh_ax.axvspan(start, start + 8, color="0.9", alpha=0.6, zorder=0)
    lh_ax.set(ylim=(0, max(trace["LH"][first:].max(), sinusoidal["LH"][first:].max()) * 1.1), ylabel="LH (IU/L)",
              xlabel="Clock time (starts at 08:00; repeats daily)", title="Model LH levels")
    lh_ax.legend(loc="upper right", fontsize=10)
    lh_ax.grid(axis="y", alpha=0.2)
    axes["scn"].step(display_hours, trace["SCN"][display], where="post", color=red, lw=1.2)
    p = cosine_model.REFERENCE
    cosine_scn = (p["scn_max"] + p["scn_min"]) / 2 + (p["scn_max"] - p["scn_min"]) / 2 * np.cos(
        2 * np.pi * (sinusoidal["time_h"][display] % 24 - p["scn_phase"]) / 24)
    axes["scn"].plot(display_hours, cosine_scn, color=blue, lw=1.2)
    axes["scn"].set(xlim=(0, 72), xticks=np.arange(0, 73, 12),
                    yticks=[SCN_MIN, parameters["scn_max"]], ylabel="SCN drive",
                    xlabel="Hours from 08:00; square high 20:00-08:00; sinusoidal peak 23:48")

    for name, (low, high) in WINDOWS.items():
        ax = axes[name]
        keep = (period >= low) & (period <= high)
        ax.plot(period[keep], licinio_power[keep], color=gray, lw=2, label="Licinio", zorder=1)
        ax.plot(period[keep], model_power[keep], ".-", color=red, lw=1.2, markersize=4,
                label="Square-wave model", zorder=2)
        ax.plot(period[keep], sinusoidal_power[keep], ".-", color=blue, lw=1.2, markersize=4,
                label="Original sinusoidal default", zorder=2)
        ax.set(xlim=(low, high), ylim=(0, None), xlabel="Period (hours)", ylabel=r"Raw $|\mathrm{FFT}|^2$",
               title="Full spectrum" if name == "full" else f"Zoom: {name}")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        ax.grid(alpha=0.2)
    axes["full"].set_xscale("log")
    ticks = [0.5, 1, 2, 4, 8, 12, 24, 36]
    axes["full"].set_xticks(ticks, labels=[str(t) for t in ticks])
    axes["full"].legend(fontsize=9)
    fig.supxlabel("FFT: 618 raw samples every 7 min from 08:00 (reported hour 104); no normalization or detrending.", fontsize=10)
    fig.savefig(HERE / "square_scn_licinio_comparison.png", dpi=180)
    plt.close(fig)
    print("Saved square_scn_licinio_comparison.png and comparison data.")


if __name__ == "__main__":
    main()
