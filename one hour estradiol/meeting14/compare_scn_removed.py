"""Compare E2 FFT power with constant mean SCN, default SCN, and Licinio.

Run: python meeting14/compare_scn_removed.py
Uses the Meeting 14 sinusoidal baseline.
Remove only SCN oscillation: hold its multiplier at its default mean, 156.
Sleep modulation is retained. Requires NumPy and Matplotlib.
"""

from pathlib import Path
import rhythm_knockout_model as model

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
PERIODS_H = np.array([1., 2., 4., 8., 12., 24.])
SCN_MEAN = (model.REFERENCE["scn_min"] + model.REFERENCE["scn_max"]) / 2
LABELS = [f"Constant SCN = {SCN_MEAN:g}", "Default SCN", "Licinio (digitized)"]


def main():
    # Preserve the 07:00 sampling window for this comparison.
    first = round(model.WARMUP_H / model.STEP_H)
    stop = first + round(model.OUTPUT_H / model.STEP_H)
    samples = []
    for label, changes in zip(LABELS, [dict(scn_min=SCN_MEAN, scn_max=SCN_MEAN), {}]):
        trace = model.simulate_endocrine(**dict(model.REFERENCE, **changes))
        samples.append(trace["E2"][first:stop:280])
        print(f"Finished {label}", flush=True)
    # Licinio's digitized day starts at 08:00; align to our 07:00 window.
    hours = np.arange(618) * 7 / 60
    day_hours, day_e2 = np.loadtxt(HERE.parent / "meeting13/data/licinio.csv",
                                  delimiter=",", skiprows=1, unpack=True)
    samples.append(np.interp(hours - 1, day_hours, day_e2, period=24))
    samples = np.array(samples)
    assert samples.shape == (3, 618) and np.isfinite(samples).all()

    # Raw squared FFT magnitude: no detrending, mean subtraction, or /N.
    power = np.abs(np.fft.rfft(samples, axis=1))**2
    frequency = np.fft.rfftfreq(samples.shape[1], d=7 / 60)
    periods = 1 / frequency[1:]  # Exclude DC (the mean), which is not a rhythm.
    bands = (periods >= 0.95 * PERIODS_H[:, None]) & (periods <= 1.05 * PERIODS_H[:, None])
    band_power = np.array([power[:, 1:][:, band].sum(axis=1) for band in bands]).T
    np.testing.assert_array_equal(bands.sum(axis=1), [7, 3, 1, 1, 1, 1])

    np.savez_compressed(HERE / "scn_removed_power.npz", labels=LABELS, constant_scn=SCN_MEAN,
                        sample_time_h=np.arange(618) * 7 / 60,
                        e2_samples=samples, frequency_per_h=frequency, power=power,
                        target_period_h=PERIODS_H, band_power=band_power)
    np.savetxt(HERE / "scn_removed_full_spectrum.csv",
               np.column_stack([frequency[1:], periods, power[:, 1:].T]),
               delimiter=",", comments="",
               header="frequency_per_h,period_h,constant_scn_power,default_scn_power,licinio_power")
    np.savetxt(HERE / "scn_removed_band_power.csv",
               np.column_stack([PERIODS_H, bands.sum(axis=1), band_power.T,
                                band_power[0] / band_power[1]]),
               delimiter=",", comments="",
               header="target_period_h,bin_count,constant_scn_power,default_scn_power,licinio_power,constant_over_default")

    fig, bar_ax = plt.subplots(figsize=(13, 8))
    fig.subplots_adjust(left=0.10, right=0.98, top=0.79, bottom=0.22)
    fig.suptitle("E2 rhythm strength: SCN comparison and Licinio", x=0.10, y=0.96,
                 ha="left", fontsize=22, fontweight="bold")
    fig.text(0.10, 0.905, f"Constant SCN = {SCN_MEAN:g} vs default cosine SCN (35-277): same mean SCN drive", fontsize=11)
    fig.text(0.10, 0.865, "Power within +/-5% of each target period; the separate sleep effect remains in both model runs.", fontsize=11)

    x = np.arange(len(PERIODS_H))
    for index, color in enumerate(["#df8b33", "#397ca8", "#727272"]):
        bars = bar_ax.bar(x + (index - 1) * 0.26, band_power[index],
                         width=0.24, color=color, label=LABELS[index])
        bar_ax.bar_label(bars, labels=[f"{v:.2g}".replace("e+0", "e").replace("e-0", "e-") for v in band_power[index]],
                         padding=5, fontsize=8)
    # Log scale makes weak and strong rhythm powers visible together.
    bar_ax.set_yscale("log")
    bar_ax.set_ylim(10**np.floor(np.log10(band_power.min()) - 0.5),
                    10**np.ceil(np.log10(band_power.max()) + 0.5))
    bar_ax.set_xticks(x, labels=[f"{p:g} h" for p in PERIODS_H])
    bar_ax.set(xlabel="Target rhythm period", ylabel=r"Band power: summed $|\mathrm{rFFT}|^2$ (log scale)")
    bar_ax.legend(loc="upper left", frameon=False, ncol=3)
    bar_ax.grid(axis="y", which="major", alpha=0.2)
    bar_ax.set_axisbelow(True)
    bar_ax.spines[["top", "right"]].set_visible(False)

    fig.text(0.10, 0.13, "618 samples every 7 min over 3 days from 07:00. Models: 96 h warmup; Licinio: digitized day repeated.", fontsize=10)
    fig.text(0.10, 0.09, "Raw abs(rFFT(E2)) squared; no /N, detrending, or smoothing. Licinio uses periodic linear interpolation.", fontsize=10)
    fig.text(0.10, 0.05, "Only SCN oscillation is removed; mean SCN drive is preserved. GnRH/LH means need not remain identical.", fontsize=10)
    fig.savefig(HERE / "scn_removed_comparison.png", dpi=180, facecolor="white")
    plt.close(fig)
    for period, constant, intact, licinio in zip(PERIODS_H, *band_power):
        print(f"{period:2g} h: constant={constant:.6g}, intact={intact:.6g}, Licinio={licinio:.6g}")
    print("Saved figure and power data in", HERE)


if __name__ == "__main__":
    main()
