"""Export current MODEL.py defaults at Licinio's seven-minute cadence.

Run from any folder: python path/to/meeting13/code/export_estradiol_csv.py
Requires NumPy. Use --output PATH to choose another destination.

Meeting 12 compare.py uses e2[97 * 2400::280][:618]: 96 h warmup,
then one hour to align with licinio.csv's 08:00 origin, then [0, 72) h
at seven-minute intervals. MODEL.py defines t=0 as 07:00. The first
CSV column keeps absolute simulation hours (97 h is the first sample);
clock_time wraps at midnight. E2 is in pg/mL, with full float precision.
Only the output duration is extended by one hour to cover the aligned
window. Every physiological parameter, warmup and integration step uses
simulate_endocrine's actual defaults, without REFERENCE overrides.
"""

from common_paths import DATA
import argparse
import csv
from pathlib import Path

import numpy as np

import MODEL


def export(destination):
    interval_h = 7 / 60
    # Earliest 08:00 at or after warmup, with model t=0 at 07:00.
    offset_h = (8 - (MODEL.WARMUP_H + 7) % 24) % 24
    start_h = MODEL.WARMUP_H + offset_h
    first = round(start_h / MODEL.STEP_H)
    stride = round(interval_h / MODEL.STEP_H)
    if not (np.isclose(first * MODEL.STEP_H, start_h, rtol=0, atol=1e-10)
            and np.isclose(stride * MODEL.STEP_H, interval_h, rtol=0, atol=1e-12)):
        raise ValueError("The clock anchor and seven-minute cadence must land on model steps.")

    trace = MODEL.simulate_endocrine(output_h=MODEL.OUTPUT_H + offset_h)
    relative_h = np.arange(0., MODEL.OUTPUT_H, interval_h)
    indices = first + np.arange(len(relative_h)) * stride
    time_h = trace["time_h"][indices]
    e2 = trace["E2"][indices]  # Direct array selection. No interpolation.
    np.testing.assert_allclose(time_h, start_h + relative_h, rtol=0, atol=1e-10)
    if not np.isfinite(e2).all():
        raise ValueError("Non-finite estradiol samples.")

    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["simulated_time_h", "clock_time", "e2_pg_mL"])
        for t, value in zip(time_h, e2):
            clock_min = round((t + 7) * 60) % (24 * 60)
            writer.writerow([format(t, ".17g"),
                             f"{clock_min // 60:02d}:{clock_min % 60:02d}",
                             format(value, ".17g")])
    print(f"Saved {len(e2)} samples to {destination.resolve()}")
    print(f"Model hours {time_h[0]:g} to {time_h[-1]:.8f}; "
          f"warmup {MODEL.WARMUP_H:g} h; stride {stride} model steps.")
    return destination


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DATA / "meeting13_estradiol.csv")
    export(parser.parse_args().output)
