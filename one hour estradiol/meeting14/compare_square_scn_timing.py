"""Compare daytime-high and nighttime-high square SCN against Licinio E2.

Only SCN phase changes: 14 = high 08:00-20:00; 2 = high 20:00-08:00.
Run this script to save the figure, seven-minute samples, and error table.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import MODEL


HERE = Path(__file__).resolve().parent
PHASES = [14, 2]
LABELS = ["SCN high 08:00–20:00", "SCN high 20:00–08:00"]
COLORS = ["#b63838", "#267aa0"]


START_H = MODEL.INITIAL_CLOCK_H + MODEL.WARMUP_H + 1  # Licinio starts at 08:00.


def main():
    hours = np.arange(0, 72, 7 / 60)
    first = round((START_H - MODEL.INITIAL_CLOCK_H) / MODEL.STEP_H)
    day_hours, day_e2 = np.loadtxt(HERE.parent / "meeting13/data/licinio.csv",
                                  delimiter=",", skiprows=1, unpack=True)
    licinio = np.interp(hours, day_hours, day_e2, period=24)
    traces, e2, lh = [], [], []
    for phase, label in zip(PHASES, LABELS):
        trace = MODEL.simulate_endocrine(output_h=73, **dict(MODEL.REFERENCE, scn_phase=phase))
        traces.append(trace)
        e2.append(trace["E2"][first::280][:len(hours)])
        lh.append(trace["LH"][first::280][:len(hours)])
        print("Finished", label, flush=True)
    e2, lh = np.array(e2), np.array(lh)
    assert e2.shape == lh.shape == (2, 618)
    assert np.isfinite(e2).all() and np.isfinite(lh).all()
    mae = np.mean(np.abs(e2 - licinio), axis=1)
    rmse = np.sqrt(np.mean((e2 - licinio)**2, axis=1))
    np.savez_compressed(HERE / "square_scn_timing.npz", hours_from_0800=hours,
                        labels=LABELS, phases=PHASES, e2=e2, lh=lh, licinio_e2=licinio,
                        mae=mae, rmse=rmse)
    np.savetxt(HERE / "square_scn_timing_samples.csv",
               np.column_stack([hours, licinio, e2.T, lh.T]), delimiter=",", comments="",
               header="hours_from_0800,licinio_e2,day_high_e2,night_high_e2,day_high_lh,night_high_lh")
    np.savetxt(HERE / "square_scn_timing_errors.csv",
               np.column_stack([PHASES, mae, rmse]), delimiter=",", comments="",
               header="scn_phase,mean_absolute_error_pg_ml,root_mean_square_error_pg_ml")

    fig, axes = plt.subplots(4, 1, figsize=(14, 12), sharex=True,
                             gridspec_kw={"height_ratios": [1.3, 1.3, 1, 0.45]})
    fig.subplots_adjust(left=0.075, right=0.98, top=0.90, bottom=0.14, hspace=0.40)
    fig.suptitle("Does nighttime-high SCN align E2 better with Licinio?", fontsize=20, fontweight="bold", y=0.975)
    fig.text(0.075, 0.935, "Only SCN timing changes; min 35, max 277. Gray E2 = digitized Licinio day repeated.", fontsize=11)
    ymax = max(60, max(trace["E2"][first:].max() for trace in traces) * 1.05)
    for index, (trace, label, color) in enumerate(zip(traces, LABELS, COLORS)):
        display = np.unique(np.r_[np.arange(first, len(trace["E2"]), 40), len(trace["E2"]) - 1])
        t = trace["time_h"][display] - START_H
        axes[index].plot(hours, licinio, color="0.65", lw=2, label="Licinio")
        axes[index].plot(t, trace["E2"][display], color=color, lw=1.2, label=label)
        axes[index].set(ylabel="E2 (pg/mL)", ylim=(0, ymax),
                        title=f"{label}  |  Mean absolute error: {mae[index]:.2f} pg/mL")
        axes[index].legend(loc="upper right", fontsize=9)
        axes[2].plot(t, trace["LH"][display], color=color, lw=1.1, label=label)
        axes[3].step(t, trace["SCN"][display], where="post", color=color, lw=1.2)
    axes[2].set(ylabel="LH (IU/L)", ylim=(0, None), title="Model LH")
    axes[2].legend(loc="upper right", fontsize=9)
    axes[3].set(ylabel="SCN", yticks=[35, 277], xlabel="Clock time (three days starting at 08:00)")
    for ax in axes:
        for start in (15, 39, 63):
            ax.axvspan(start, start + 8, color="0.9", alpha=0.6, zorder=0)
        ax.set(xlim=(0, 72), xticks=np.arange(0, 73, 6))
        ax.tick_params(axis="x", labelbottom=True)
        ax.grid(axis="y", alpha=0.15)
    axes[-1].xaxis.set_major_formatter(FuncFormatter(lambda h, _: f"{int(h + 8) % 24:02d}:00"))
    change = 100 * (mae[0] - mae[1]) / mae[0]
    fig.text(0.075, 0.077, f"Nighttime-high changes mean absolute error by {-change:+.1f}% relative to daytime-high (lower is better).", fontsize=11)
    fig.text(0.075, 0.047, "Errors: 618 samples every 7 min from 08:00; no shifting, rescaling, or fitting to Licinio.", fontsize=10)
    fig.text(0.075, 0.023, "Sleep remains 23:00–07:00 (shading). Licinio is one digitized day repeated, not three independent days.", fontsize=10)
    fig.savefig(HERE / "square_scn_timing_comparison.png", dpi=180)
    plt.close(fig)
    for label, error, root_error, values in zip(LABELS, mae, rmse, e2):
        print(f"{label}: MAE={error:.6f}, RMSE={root_error:.6f}, E2 range={values.min():.3f}–{values.max():.3f}")
    print(f"Nighttime-high MAE improvement: {change:.2f}%")


if __name__ == "__main__":
    main()
