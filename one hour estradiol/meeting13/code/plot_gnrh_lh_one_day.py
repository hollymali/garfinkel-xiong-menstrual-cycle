"""Plot and audit one day of the CURRENT adjacent MODEL.py, without copied equations.

Run from any directory (requires NumPy and Matplotlib):
    python "meeting13/code/plot_gnrh_lh_one_day.py" --check-half-step

The figure uses the first 24 h after MODEL.WARMUP_H, with every parameter
read from MODEL.REFERENCE. MODEL.simulate_endocrine returns the actual GnRH
state; no GnRH reconstruction or illustrative input is used. The full default
output is integrated so an event near the day boundary can be followed into
the next pulse interval. No smoothing, resampling, or time shift is plotted.

Pulse matching is an audit, not an assumption: integer phi crossings identify
input events; independent local maxima detect GnRH and LH peaks. Each event
is checked for exactly one peak of each state before the next input event.
Lag means LH-peak time minus the GnRH event/peak time, on the integration grid.
The optional half-step run measures numerical sensitivity, not a second dataset.

Outputs, beside this script:
    gnrh_lh_one_day_model_overlay.png
    gnrh_lh_one_day_verification.json
    gnrh_lh_one_day_pulse_lags.csv
"""

from common_paths import MEETING, DATA, FIGURES, CHECKS

import argparse
import csv
import hashlib
import importlib.util
import inspect
import json
from pathlib import Path
import platform
import sys

sys.dont_write_bytecode = True

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np


HERE = Path(__file__).resolve().parent
MODEL_PATH = MEETING / "MODEL.py"
STEM = DATA / "gnrh_lh_one_day"
DAY_H = 24.0


def load_model():
    """Use the adjacent MODEL.py explicitly, regardless of working directory."""
    spec = importlib.util.spec_from_file_location("meeting13_gnrh_lh_source", MODEL_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    signature = inspect.signature(module.simulate_endocrine)
    for key, value in module.REFERENCE.items():
        if signature.parameters[key].default != value:
            raise ValueError(f"MODEL.REFERENCE differs from simulate_endocrine: {key}")
    return module


def local_maxima(values):
    """Unthresholded sampled local maxima; no minimum prominence or forced count."""
    return np.flatnonzero((values[1:-1] > values[:-2])
                          & (values[1:-1] >= values[2:])) + 1


def run_and_analyze(model, step_h):
    start_h = float(model.WARMUP_H)
    stop_h = start_h + DAY_H
    # At least one maximum-length pulse interval after the displayed day.
    followup_h = (model.REFERENCE["period_max"]
                  * max(1.0, model.REFERENCE["sleep_multiplier"]) / 60.0)
    output_h = max(float(model.OUTPUT_H), DAY_H + followup_h + step_h)
    trace = model.simulate_endocrine(
        output_h=output_h, warmup_h=start_h, step_h=step_h,
        **dict(model.REFERENCE))
    for key in ("time_h", "GnRH", "LH", "phi"):
        if key not in trace:
            raise ValueError(f"Current MODEL.py does not return {key}; refusing to invent data")
        if not np.isfinite(trace[key]).all():
            raise ValueError(f"Non-finite output in {key}")
    t, g, lh, phi = (trace[key] for key in ("time_h", "GnRH", "LH", "phi"))
    np.testing.assert_allclose(np.diff(t), step_h, rtol=0, atol=1e-12)
    if np.any(g < 0) or np.any(lh < 0):
        raise ValueError("Negative GnRH or LH state")

    # Check returned LH against the actual Euler recurrence in this MODEL.py.
    expected_lh = lh[:-1] + step_h * (
        model.REFERENCE["lh_gnrh_gain"] * g[:-1]
        - 60 * np.log(2) / model.REFERENCE["lh_half_life_min"] * lh[:-1])
    np.testing.assert_allclose(lh[1:], expected_lh, rtol=1e-13, atol=1e-13)

    crossings = np.diff(np.floor(phi))
    if np.any((crossings != 0) & (crossings != 1)):
        raise ValueError("Unexpected multiple or reverse phase crossings in one step")
    events = np.flatnonzero(crossings == 1) + 1
    gp, lp = local_maxima(g), local_maxima(lh)
    day_events = events[(t[events] >= start_h) & (t[events] < stop_h)]
    if not len(day_events):
        raise ValueError("No GnRH events in the selected day")
    rows = []
    for number, event in enumerate(day_events, 1):
        position = np.searchsorted(events, event)
        if position + 1 == len(events):
            raise ValueError("Insufficient follow-up to the next GnRH event")
        next_event = events[position + 1]
        g_peaks = gp[(gp >= event) & (gp < next_event)]
        l_peaks = lp[(lp >= event) & (lp < next_event)]
        gn_peak = int(g_peaks[0]) if len(g_peaks) == 1 else None
        lh_peak = int(l_peaks[0]) if len(l_peaks) == 1 else None
        row = {
            "pulse_number": number,
            "gnrh_event_model_hour": float(t[event]),
            "gnrh_event_hours_after_warmup": float(t[event] - start_h),
            "next_gnrh_event_model_hour": float(t[next_event]),
            "gnrh_local_peak_count_in_interval": len(g_peaks),
            "lh_local_peak_count_in_interval": len(l_peaks),
            "gnrh_peak_at_event": gn_peak == int(event),
            "gnrh_peak_model_hour": None if gn_peak is None else float(t[gn_peak]),
            "lh_peak_model_hour": None if lh_peak is None else float(t[lh_peak]),
            "peak_lag_minutes": (None if gn_peak is None or lh_peak is None
                                 else float(60 * (t[lh_peak] - t[gn_peak]))),
            "gnrh_peak_model_units": None if gn_peak is None else float(g[gn_peak]),
            "lh_peak_IU_per_L": None if lh_peak is None else float(lh[lh_peak]),
            "lh_peak_within_displayed_day": (None if lh_peak is None
                                             else bool(t[lh_peak] < stop_h)),
        }
        rows.append(row)
    one_to_one = all(row["gnrh_peak_at_event"]
                     and row["lh_local_peak_count_in_interval"] == 1
                     and row["peak_lag_minutes"] > 0 for row in rows)
    lags = np.array([row["peak_lag_minutes"] for row in rows
                     if row["peak_lag_minutes"] is not None])
    day = (t >= start_h) & (t <= stop_h)
    day_lh_peaks = lp[(t[lp] >= start_h) & (t[lp] < stop_h)]
    stats = {
        "window_model_hours": [start_h, stop_h],
        "window_clock_hours": [float((start_h + 7) % 24), float((stop_h + 7) % 24)],
        "step_seconds": float(step_h * 3600),
        "full_integration_output_hours": output_h,
        "gnrh_events_in_day": len(rows),
        "gnrh_local_peaks_in_day": int(np.count_nonzero((t[gp] >= start_h) & (t[gp] < stop_h))),
        "lh_local_peaks_in_day": len(day_lh_peaks),
        "one_delayed_lh_peak_per_gnrh_event": bool(one_to_one),
        "events_with_lh_peak_after_displayed_day": sum(
            row["lh_peak_within_displayed_day"] is False for row in rows),
        "peak_lag_minutes": {
            "matched_count": len(lags),
            "minimum": float(lags.min()) if len(lags) else None,
            "median": float(np.median(lags)) if len(lags) else None,
            "maximum": float(lags.max()) if len(lags) else None,
        },
        "unshifted_pearson_r_of_states_in_day": float(np.corrcoef(g[day], lh[day])[0, 1]),
        "lh_euler_recurrence_max_abs_error": float(np.max(np.abs(lh[1:] - expected_lh))),
        "normalization": {"GnRH_day_max": float(g[day].max()),
                          "LH_day_max_IU_per_L": float(lh[day].max())},
    }
    return trace, rows, stats


def make_figure(trace, rows, stats, parameters):
    start_h, stop_h = stats["window_model_hours"]
    t = trace["time_h"] - start_h
    day = (t >= 0) & (t <= DAY_H)
    g = trace["GnRH"] / stats["normalization"]["GnRH_day_max"]
    lh = trace["LH"] / stats["normalization"]["LH_day_max_IU_per_L"]
    colors = {"g": "#007C91", "l": "#C34A28"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titleweight": "bold", "savefig.facecolor": "white"})
    fig = plt.figure(figsize=(14.5, 8.5), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=(1.6, 1))
    overlay = fig.add_subplot(grid[0, :])
    detail = fig.add_subplot(grid[1, 0])
    delay = fig.add_subplot(grid[1, 1])
    verdict = ("One delayed LH peak per GnRH pulse" if stats["one_delayed_lh_peak_per_gnrh_event"]
               else "GnRH and LH pulse matching: see verification report")
    fig.suptitle(f"{verdict}  |  current Meeting 13 model", fontsize=17, fontweight="bold")

    overlay.plot(t[day], g[day], color=colors["g"], lw=1.25,
                 label="GnRH state / its daily maximum")
    overlay.plot(t[day], lh[day], color=colors["l"], lw=1.65,
                 label="LH state / its daily maximum")
    # Shade the actual returned sleep indicator, without imposing a schedule.
    overlay.fill_between(t[day], 0, 1, where=trace["sleep_indicator"][day].astype(bool),
                         transform=overlay.get_xaxis_transform(), color="#C7D0DC",
                         alpha=.25, label="Model sleep interval", zorder=0)
    for row in rows:
        if row["lh_peak_model_hour"] is not None and row["lh_peak_within_displayed_day"]:
            index = int(np.argmin(np.abs(trace["time_h"] - row["lh_peak_model_hour"])))
            overlay.scatter(t[index], lh[index], s=17, color=colors["l"], zorder=4)
    overlay.set(xlim=(0, DAY_H), ylim=(0, 1.09), ylabel="Fraction of each state's daily maximum",
                title=f"A   One day: model hours {start_h:g}\u2013{stop_h:g}, after {start_h:g} h warmup")
    ticks = np.arange(0, 25, 3)
    clock_start = (start_h + 7) % 24
    overlay.set_xticks(ticks, [f"{int((clock_start + tick) % 24):02d}:00" for tick in ticks])
    overlay.set_xlabel("Model clock time (last tick is the following day)")
    overlay.legend(loc="upper left", ncols=3, fontsize=10, frameon=False)
    overlay.grid(axis="y", alpha=.2)

    matched = [r for r in rows if r["peak_lag_minutes"] is not None and r["gnrh_peak_at_event"]]
    if matched:
        # A typical event, chosen by proximity to the median lag, away from boundaries.
        candidates = [r for r in matched if 1 < r["gnrh_event_hours_after_warmup"] < 22] or matched
        representative = min(candidates, key=lambda r: abs(
            r["peak_lag_minutes"] - stats["peak_lag_minutes"]["median"]))
        event_h = representative["gnrh_event_hours_after_warmup"]
        minutes = 60 * (t - event_h)
        region = (minutes >= -5) & (minutes <= 55)
        detail.plot(minutes[region], g[region], color=colors["g"], lw=1.5)
        detail.plot(minutes[region], lh[region], color=colors["l"], lw=1.8)
        lag = representative["peak_lag_minutes"]
        detail.axvline(0, color=colors["g"], lw=1, ls=":")
        detail.axvline(lag, color=colors["l"], lw=1, ls=":")
        height = max(g[region].max(), lh[region].max()) * 1.08
        detail.annotate("", xy=(0, height), xytext=(lag, height),
                        arrowprops={"arrowstyle": "<->", "color": "#303840"})
        detail.text(lag / 2, height * 1.04, f"{lag:.2f} min peak delay", ha="center", fontsize=10)
        detail.set(xlim=(-5, 55), ylim=(0, height * 1.25),
                   title=f"B   Pulse {representative['pulse_number']}: LH is broader",
                   xlabel="Minutes from this GnRH peak", ylabel="Same normalization as panel A")
        x = [r["gnrh_event_hours_after_warmup"] for r in matched]
        y = [r["peak_lag_minutes"] for r in matched]
        delay.plot(x, y, "o-", color=colors["l"], lw=1, ms=4)
        median = stats["peak_lag_minutes"]["median"]
        delay.axhline(median, color="#59636E", lw=1, ls="--")
        spread = max(.1, max(y) - min(y))
        delay.set_ylim(min(y) - .3 * spread, max(y) + .7 * spread)
        lag_stats = stats["peak_lag_minutes"]
        delay.text(.03, .95, f"{len(matched)}/{len(rows)} paired pulses\n"
                   f"Median {median:.2f} min; range {lag_stats['minimum']:.2f}\u2013"
                   f"{lag_stats['maximum']:.2f} min", transform=delay.transAxes,
                   va="top", fontsize=10)
    delay.set(xlim=(0, DAY_H), title="C   Peak delay measured for each pulse",
              xlabel="GnRH event time (hours after warmup)", ylabel="LH peak \u2212 GnRH peak (minutes)")
    delay.xaxis.set_major_locator(MultipleLocator(6))
    detail.grid(alpha=.18)
    delay.grid(alpha=.18)
    fig.supxlabel(
        f"Direct MODEL.py states; baseline REFERENCE parameters; {stats['step_seconds']:g} s Euler grid. "
        "No smoothing or time shift.\n"
        f"Clearance half-lives: GnRH {parameters['gnrh_half_life_min']:g} min, "
        f"LH {parameters['lh_half_life_min']:g} min. Peak delay describes this simulated day; "
        "LH is a filtered response, not an exact copy.", fontsize=10)
    path = FIGURES / (STEM.name + "_model_overlay.png")
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check-half-step", action="store_true",
                        help="Also rerun at half the model step to audit numerical sensitivity")
    args = parser.parse_args()
    model_hash = hashlib.sha256(MODEL_PATH.read_bytes()).hexdigest()
    model = load_model()
    print(f"Simulating {MODEL_PATH} at its baseline defaults...", flush=True)
    trace, rows, stats = run_and_analyze(model, model.STEP_H)
    report = {
        "model_file": str(MODEL_PATH), "model_sha256": model_hash,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "software": {"python": platform.python_version(), "numpy": np.__version__,
                     "matplotlib": matplotlib.__version__},
        "parameters": dict(model.REFERENCE),
        "gnrh_measure": "Direct GnRH state returned by MODEL.simulate_endocrine; not reconstructed",
        "window_selection": "First 24 hours after MODEL.WARMUP_H; no search for a favorable day",
        "pulse_matching_method": (
            "Events are floor(phi) increments, recorded at the post-jump sample i+1. "
            "Detect all sampled local maxima independently, without prominence thresholds. "
            "Count maxima of each state from each event (inclusive) to the next event (exclusive). "
            "A one-to-one match requires one GnRH maximum at the event and one later LH maximum. "
            "Follow the final event beyond the plotted day if necessary."),
        "lag_definition": "LH local peak time minus GnRH local peak time; positive means LH later",
        "limitations": (
            "This deterministic baseline day supports only a model-output comparison, not biological "
            "validation or a parameter-independent fixed lag. Peak delay is not an explicit transport "
            "delay. Traces are individually divided by daily maxima for plotting, so visual height "
            "does not compare concentrations. Lag estimates are on the Euler time grid."),
        "baseline": stats,
    }
    if args.check_half_step:
        print("Checking half-step numerical sensitivity...", flush=True)
        _, fine_rows, fine_stats = run_and_analyze(model, model.STEP_H / 2)
        same_count = len(rows) == len(fine_rows)
        fine_report = {"statistics": fine_stats, "same_event_count": same_count}
        if (same_count and stats["one_delayed_lh_peak_per_gnrh_event"]
                and fine_stats["one_delayed_lh_peak_per_gnrh_event"]):
            differences = np.array([b["peak_lag_minutes"] - a["peak_lag_minutes"]
                                    for a, b in zip(rows, fine_rows)])
            fine_report["max_absolute_pulse_lag_change_minutes"] = float(np.abs(differences).max())
            fine_report["comparison"] = "Paired by chronological event number in each run"
        report["half_step_check"] = fine_report
    if hashlib.sha256(MODEL_PATH.read_bytes()).hexdigest() != model_hash:
        raise RuntimeError("MODEL.py changed during analysis; rerun for consistent provenance")
    figure_path = make_figure(trace, rows, stats, model.REFERENCE)
    csv_path = STEM.with_name(STEM.name + "_pulse_lags.csv")
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    report_path = CHECKS / (STEM.name + "_verification.json")
    report["files"] = {"figure": str(figure_path.relative_to(MEETING)),
                       "pulse_lags": str(csv_path.relative_to(MEETING))}
    report_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(stats, indent=2), flush=True)
    for path in (figure_path, csv_path, report_path):
        print(f"Saved: {path}", flush=True)


if __name__ == "__main__":
    main()
