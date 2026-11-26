"""Plot the saved CSV with clock-time labels, without running the model.

Run: python -B meeting13/code/plot_estradiol_csv.py
"""

from common_paths import DATA, FIGURES
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    source = DATA / "meeting13_estradiol.csv"
    with source.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    simulation_h = np.array([float(row["simulated_time_h"]) for row in rows])
    e2 = np.array([float(row["e2_pg_mL"]) for row in rows])
    clock_min = np.array([
        60 * int(row["clock_time"].split(":")[0])
        + int(row["clock_time"].split(":")[1]) for row in rows
    ])
    increments = np.diff(clock_min) % 1440
    if len(rows) != 618 or not np.all(increments == 7):
        raise ValueError("Expected 618 samples with seven-minute clock increments.")
    np.testing.assert_allclose(np.diff(simulation_h) * 60, 7, rtol=0, atol=2e-12)
    np.testing.assert_array_equal(np.rint((simulation_h + 7) * 60).astype(int) % 1440,
                                  clock_min)
    if not np.isfinite(e2).all():
        raise ValueError("CSV contains non-finite E2 values.")

    # Unwrap midnight from the actual CSV clock labels to keep rows chronological.
    x = np.r_[clock_min[0], clock_min[0] + np.cumsum(increments)] / 60
    start, end = x[0], x[0] + 72
    ticks = np.arange(start, end + 1, 4)
    labels = []
    for hour in ticks:
        label = f"{int(hour) % 24:02d}:00"
        if (hour - start) % 24 == 0:
            label = f"Day {int((hour - start) // 24) + 1}\n{label}"
        labels.append(label)

    fig, ax = plt.subplots(figsize=(14, 4.6), layout="constrained")
    ax.plot(x, e2, color="#18699a", linewidth=1.0, marker=".", markersize=2.5)
    for boundary in (start + 24, start + 48):
        ax.axvline(boundary, color="#b8c1c9", linewidth=.8, linestyle="--")
    ax.set(title="Meeting 13 estradiol: seven-minute CSV samples",
           xlabel="Clock time (HH:MM)", ylabel="E2 (pg/mL)",
           xlim=(start, end), ylim=(0, None))
    ax.set_xticks(ticks, labels, fontsize=8)
    ax.grid(axis="y", color="#e1e5e9", linewidth=.6)
    ax.spines[["top", "right"]].set_visible(False)
    destination = FIGURES / "meeting13_estradiol_clock_time.png"
    fig.savefig(destination, dpi=180, facecolor="white")
    plt.close(fig)
    print(f"Saved {destination}")
    print(f"Checked {len(rows)} CSV rows: every 7 minutes, clock labels match simulation time.")
    print(f"First: t={simulation_h[0]:g} h, {rows[0]['clock_time']}, E2={e2[0]:.6f} pg/mL")
    print(f"Last: t={simulation_h[-1]:.8f} h, {rows[-1]['clock_time']}, E2={e2[-1]:.6f} pg/mL")
    print(f"E2 range: {e2.min():.6f} to {e2.max():.6f} pg/mL")


if __name__ == "__main__":
    main()
