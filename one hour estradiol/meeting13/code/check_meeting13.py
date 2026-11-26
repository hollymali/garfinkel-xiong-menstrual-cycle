"""Numerical regression, independent equations, Windows parity, and GUI checks.

Run: python -B "meeting13/code/check_meeting13.py"
Requires NumPy and Matplotlib. Meeting 12 is imported read only.
"""

from common_paths import MEETING, PROJECT, DATA, CHECKS, PREVIEWS
import ast
import hashlib
import importlib.util
import inspect
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from unittest.mock import patch

sys.dont_write_bytecode = True
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = PROJECT
sys.path.insert(0, str(HERE))
import MODEL
import parameter_sweep as sweep

EXPONENTS = ("e2_feedback_exponent", "n_period_exponent", "n_amplitude_exponent")
REPORT = {}


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def note(message):
    print(message, flush=True)


def verify_sources():
    manifest = json.loads((CHECKS / "setup_manifest.json").read_text())
    actual = {str(p.relative_to(ROOT / "meeting12")): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in sorted((ROOT / "meeting12").rglob("*")) if p.is_file()}
    expected = manifest.get("current_meeting12_snapshot", manifest["meeting12_snapshot"])
    assert actual == expected, "Meeting 12 changed since its last recorded source snapshot"
    REPORT["meeting12_files_unchanged"] = len(actual)
    for path in (MEETING / "MODEL.py", HERE / "parameter_sweep.py", ROOT / "create_meeting13.py"):
        ast.parse(path.read_text(encoding="utf-8"), filename=str(path))


def verify_model():
    legacy = load_module("meeting12_sweep_readonly", ROOT / "meeting12/sweep_model.py")
    fixed = load_module("meeting12_fixed_readonly", ROOT / "meeting12/model.py")
    assert "central_hill_exponent" not in MODEL.KEYS
    assert set(MODEL.KEYS) == set(MODEL.REFERENCE)
    assert len(MODEL.KEYS) == 23
    signature = inspect.signature(MODEL.simulate_endocrine)
    for key, value in MODEL.REFERENCE.items():
        assert signature.parameters[key].default == value, key
    for key in EXPONENTS:
        assert MODEL.REFERENCE[key] == 2.36
        assert sweep.DOMAIN[key] == (1., 5.)
        assert key not in sweep.RANGES and key not in sweep.LEGACY_REFERENCE
    for key, value in legacy.REFERENCE.items():
        if key != "central_hill_exponent":
            assert MODEL.REFERENCE[key] == value, key
    runner = MODEL.cached_runner()
    if os.name == "nt":
        assert runner is not None, "Windows accelerated solver must be tested on Windows"
    REPORT["windows_acceleration_tested"] = runner is not None

    # Full 96 h warmup + 73 h output: reproduce the original shared h=2.36.
    old = legacy.simulate_endocrine(output_h=73, **legacy.REFERENCE)
    baseline = MODEL.simulate_endocrine(output_h=73, **MODEL.REFERENCE)
    for key in old:
        np.testing.assert_array_equal(baseline[key], old[key], err_msg=key)
    REPORT["shared_2_36_regression"] = "bit-for-bit identical for all states over 169 hours"
    REPORT["exponent_defaults"] = {key: MODEL.REFERENCE[key] for key in EXPONENTS}
    del old
    fast = MODEL.simulate_retained(MODEL.REFERENCE, output=73)
    first = round(96 / MODEL.STEP_H)
    max_errors = {}
    for key in ("LH", "E2"):
        np.testing.assert_allclose(fast[key], baseline[key][first:], rtol=1e-9, atol=1e-9)
        max_errors[key] = float(np.max(np.abs(fast[key] - baseline[key][first:])))
    REPORT["full_run_solver_max_absolute_error"] = max_errors
    del baseline, fast
    note("169-hour shared-2.36 regression passed; full-run Python/Windows parity passed.")

    # The latest fixed Meeting 12 default is 2.36; it remains reproducible too.
    old_time, old_e2 = fixed.simulate_e2()
    raw = MODEL.simulate_endocrine(output_h=73,
        **dict(MODEL.REFERENCE, **dict.fromkeys(EXPONENTS, 2.36)))
    np.testing.assert_array_equal(raw["time_h"], old_time)
    np.testing.assert_allclose(raw["E2"], old_e2, rtol=1e-10, atol=1e-10)
    REPORT["meeting12_current_2_36_baseline_reproduced"] = True
    del raw, old_time, old_e2

    cases = [tuple(1 if i == j else 2.36 for i in range(3)) for j in range(3)]
    cases += [tuple(5 if i == j else 2.36 for i in range(3)) for j in range(3)]
    cases += list(itertools.permutations((1, 2.36, 5)))
    for exponents in cases:
        parameters = dict(MODEL.REFERENCE, **dict(zip(EXPONENTS, exponents)))
        raw = MODEL.simulate_endocrine(output_h=3, warmup_h=0, **parameters)
        dt = MODEL.STEP_H
        feedback, period, amplitude = exponents
        n, e, g, phi = (raw[key] for key in ("N", "E2", "GnRH", "phi"))
        n0 = 30.2**feedback / (30.2**feedback + 19**feedback)
        np.testing.assert_allclose(n[0], n0, rtol=1e-14)
        target = 30.2**feedback / (30.2**feedback + e[:-1]**feedback)
        np.testing.assert_allclose(n[1:], n[:-1] + dt*(target - n[:-1]), rtol=1e-14)
        interval = (76.73 - (76.73-67.5)*n[:-1]**period/(1+n[:-1]**period))
        interval *= np.where(raw["sleep_indicator"][:-1], parameters["sleep_multiplier"], 1.)
        np.testing.assert_allclose(phi[1:], phi[:-1] + 60*dt/interval, rtol=1e-14)
        scn = 156 + 121*np.cos(2*np.pi*(raw["time_h"][:-1] % 24 - 16.8)/24)
        jump = n[:-1]**amplitude/(1+n[:-1]**amplitude)*scn*np.diff(np.floor(phi))
        assert np.count_nonzero(jump) >= 2
        expected_g = g[:-1] - dt*60*np.log(2)/4.09*g[:-1] + jump
        np.testing.assert_allclose(g[1:], expected_g, rtol=1e-13, atol=1e-13)
        fast = MODEL.simulate_retained(parameters, warm=0, output=3)
        for key in ("LH", "E2"):
            np.testing.assert_allclose(fast[key], raw[key], rtol=1e-9, atol=1e-9)
    REPORT["independent_equations_and_fast_serialization_cases"] = len(cases)

    parameters = dict(MODEL.REFERENCE, e2_feedback_exponent=1, n_period_exponent=5)
    raw = MODEL.simulate_endocrine(output_h=3, warmup_h=1, **parameters)
    with patch.object(MODEL, "cached_runner", return_value=None):
        fallback = MODEL.simulate_retained(parameters, warm=1, output=3)
    for key in ("LH", "E2"):
        np.testing.assert_array_equal(fallback[key], raw[key][round(1/MODEL.STEP_H):])
    for key in EXPONENTS:
        for invalid in (0, -1, float("nan"), float("inf")):
            parameters = dict(MODEL.REFERENCE, **{key: invalid})
            for solve in (lambda: MODEL.simulate_endocrine(output_h=.01, warmup_h=0, **parameters),
                          lambda: MODEL.simulate_retained(parameters, warm=0, output=.01)):
                try:
                    solve()
                except ValueError:
                    pass
                else:
                    raise AssertionError(f"Accepted {key}={invalid}")
    REPORT["python_fallback_and_invalid_exponents"] = "passed"
    note("Independent equations, all 12 mixed/boundary cases, fallback and invalid-input checks passed.")


def verify_sleep_multiplier():
    legacy = load_module("meeting12_sleep_readonly", ROOT / "meeting12/sweep_model.py")
    for multiplier in (1., 1.55, 1.57, 3.14):
        parameters = dict(MODEL.REFERENCE, sleep_multiplier=multiplier)
        raw = MODEL.simulate_endocrine(warmup_h=0, output_h=48, **parameters)
        old = legacy.simulate_endocrine(warmup_h=0, output_h=48,
            **dict(legacy.REFERENCE, sleep_multiplier=multiplier))
        for key in old:
            np.testing.assert_array_equal(raw[key], old[key], err_msg=f"{multiplier}: {key}")
        # Relative to 07:00, sleep occupies [16, 24) on each elapsed day.
        # This includes both sides of 23:00, midnight and 07:00 over two days.
        expected_sleep = (raw["time_h"] % 24 >= 16).astype(float)
        np.testing.assert_array_equal(raw["sleep_indicator"], expected_sleep)
        assert raw["sleep_indicator"].dtype == np.dtype(float)
        fast = MODEL.simulate_retained(parameters, warm=0, output=48)
        old_fast = legacy.simulate_retained(
            dict(legacy.REFERENCE, sleep_multiplier=multiplier), warm=0, output=48)
        for key in old_fast:
            np.testing.assert_array_equal(fast[key], old_fast[key], err_msg=f"{multiplier}: fast {key}")
        for key in ("LH", "E2"):
            np.testing.assert_allclose(fast[key], raw[key], rtol=1e-9, atol=1e-9)
    REPORT["direct_sleep_multiplier"] = (
        "all states and accelerated outputs bit-for-bit unchanged over 48 hours at "
        "sleep multipliers 1, 1.55, 1.57 and 3.14; sleep boundaries and indicator preserved")
    note("Direct sleep multiplier regression, clock boundaries and Python/Windows parity passed.")


def verify_gui():
    explorer = sweep.ParameterExplorer(plt)
    explorer.timer.stop()

    def finish():
        deadline = time.monotonic() + 90
        while explorer.pending is not None or explorer.future is not None:
            assert time.monotonic() < deadline, "Live update timed out"
            explorer.poll()
            time.sleep(.01)
        assert explorer.result is not None, explorer.status.get_text()
        assert explorer.result["parameters"] == explorer.parameters

    try:
        finish()
        assert len(plt.get_fignums()) == 1
        assert explorer.group == "Steepness"
        assert set(EXPONENTS) <= set(explorer.sliders)
        assert "central_hill_exponent" not in explorer.sliders
        for key in EXPONENTS:
            slider = explorer.sliders[key]
            assert (slider.val, slider.valmin, slider.valmax) == (2.36, 1, 5)
        original_trace = explorer.result["trace"]
        original_fft = explorer.fft_lines["full"].get_ydata().copy()
        reference_fft = {key: axis.lines[0].get_ydata().copy()
                         for key, axis in explorer.fft_axes.items()}
        for key, value in zip(EXPONENTS, (1.5, 4.5, 1.5)):
            explorer.sliders[key].set_val(value)
            finish()
            assert explorer.parameters[key] == value
            assert all(explorer.parameters[other] == 2.36 for other in EXPONENTS if other != key)
            line = explorer.plot_lines[0]
            previous = np.interp(line.get_xdata() + sweep.VIEW_START,
                                 original_trace["time_h"], original_trace["E2"])
            assert not np.allclose(previous, line.get_ydata())
            for state, line in zip(("E2", "LH"), explorer.plot_lines):
                displayed = np.interp(line.get_xdata() + sweep.VIEW_START,
                                     explorer.result["trace"]["time_h"],
                                     explorer.result["trace"][state])
                np.testing.assert_allclose(line.get_ydata(), displayed, rtol=1e-10)
            assert not np.allclose(original_fft, explorer.fft_lines["full"].get_ydata())
            # FFT values must come from the currently displayed model trace.
            values = explorer.result["trace"]["E2"][2400:2400 + len(sweep.FFT_HOURS)*280:280]
            # Model t=0 is 07:00; after 96 h warmup, t=97 is Licinio's 08:00.
            sample_times = explorer.result["trace"]["time_h"][2400:2400 + len(sweep.FFT_HOURS)*280:280]
            assert len(sample_times) == 618
            np.testing.assert_allclose(sample_times, 97 + np.arange(618)*7/60, rtol=0, atol=1e-10)
            period, power = sweep.fft_spectrum(values)
            keep = (period >= .5) & (period <= 36)
            np.testing.assert_array_equal(explorer.fft_lines["full"].get_ydata(), power[keep])
        explorer.oat_check.set_active(0)
        for key, value in zip(EXPONENTS, (2., 4., 5.)):
            explorer.textboxes[key].set_val(str(value))
        finish()
        assert [explorer.parameters[key] for key in EXPONENTS] == [2, 4, 5]
        explorer.submit_number(EXPONENTS[0], "6")
        assert explorer.parameters[EXPONENTS[0]] == 2
        explorer.reset()
        finish()
        assert explorer.parameters == MODEL.REFERENCE
        np.testing.assert_array_equal(explorer.fft_lines["full"].get_ydata(), original_fft)
        for key, line in zip(("E2", "LH"), explorer.plot_lines):
            assert len(line.get_xdata()) > 1000
        for key, axis in explorer.fft_axes.items():
            np.testing.assert_array_equal(axis.lines[0].get_ydata(), reference_fft[key])
        for group in sweep.GROUPS:
            explorer.change_group(group)
            explorer.figure.canvas.draw()
        explorer.change_group("Robustness")
        table_text = [cell.get_text().get_text() for cell in explorer.robustness_table.get_celld().values()]
        assert "Shared central exponent (historical)" in table_text
        assert all(not any(key in text for text in table_text) for key in EXPONENTS)
        assert any("no validated passing ranges" in text.get_text() for text in explorer.row_artists)
        explorer.figure.savefig(PREVIEWS / "historical_ranges_preview.png", dpi=110)
        explorer.change_group("Literature grounded")
        explorer.textboxes["scn_phase"].set_val("23:48")
        finish()
        assert np.isclose(explorer.parameters["scn_phase"], 16.8)
        explorer.change_group("Steepness")
        explorer.toggle_scale()
        explorer.boundary_buttons[EXPONENTS[0], "low"]._observers.process("clicked", None)
        finish()
        assert explorer.parameters[EXPONENTS[0]] == explorer.sliders[EXPONENTS[0]].valmin
        explorer.reset()
        finish()
        explorer.toggle_scale()
        # Show the original one-at-a-time mode and all three full-range sliders.
        explorer.oat_check.set_active(0)
        finish()
        explorer.figure.savefig(PREVIEWS / "parameter_sweep.png", dpi=130)
        REPORT["gui"] = "single window; all tabs; each slider updates trace/FFT; joint edits; reset; bounds; clock input"
        REPORT["historical_range_labels"] = "shared historical exponent only; independent ranges unvalidated"
        REPORT["default_three_day_target"] = explorer.status.get_text()
    finally:
        explorer.close()
        plt.close(explorer.figure)
    note("GUI, FFT updates, independent/joint controls, reset, all tabs and historical labels passed.")


def verify_interactive_backend():
    if os.name != "nt":
        return
    plt.switch_backend("TkAgg")
    explorer = sweep.ParameterExplorer(plt)
    window = explorer.figure.canvas.manager.window
    window.withdraw()
    deadline = time.monotonic() + 30

    def ready():
        if explorer.result is not None or time.monotonic() > deadline:
            window.quit()
        else:
            window.after(50, ready)

    try:
        window.after(50, ready)
        window.mainloop()
        assert explorer.result is not None, explorer.status.get_text()
        assert explorer.result["parameters"] == MODEL.REFERENCE
        REPORT["windows_interactive_backend"] = "TkAgg window, event loop and asynchronous solver update passed"
    finally:
        explorer.close()
        plt.close(explorer.figure)
        plt.switch_backend("Agg")
    note("Windows interactive plot backend and timer-driven model update passed.")


def verify_setup():
    with tempfile.TemporaryDirectory(prefix="setup_check_") as folder:
        destination = Path(folder) / "Meeting 13"
        command = [sys.executable, "-B", str(ROOT / "create_meeting13.py"),
                   "--source", str(ROOT / "meeting12"), "--output", str(destination)]
        for _ in range(2):
            subprocess.run(command, check=True, capture_output=True)
        for filename, current in (("MODEL.py", MEETING / "MODEL.py"),
                                  ("code/parameter_sweep.py", HERE / "parameter_sweep.py"),
                                  ("code/common_paths.py", HERE / "common_paths.py"),
                                  ("data/licinio.csv", DATA / "licinio.csv")):
            assert (destination / filename).read_bytes() == current.read_bytes()
        (destination / "MODEL.py").write_text("# Existing user edits\n")
        before = (destination / "code/parameter_sweep.py").read_bytes()
        result = subprocess.run(command, capture_output=True)
        assert result.returncode != 0 and b"Refusing to replace" in result.stderr
        assert (destination / "MODEL.py").read_text() == "# Existing user edits\n"
        assert (destination / "code/parameter_sweep.py").read_bytes() == before
    REPORT["setup"] = "reproducible, idempotent and refuses to overwrite different files"
    note("Setup reproduction and existing-file protection passed.")


if __name__ == "__main__":
    started = time.monotonic()
    verify_sources()
    verify_model()
    verify_sleep_multiplier()
    # Interactive backends coalesce idle redraws. Agg draws synchronously, so
    # defer those redundant widget redraws; explicit draws and previews remain.
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    with patch.object(FigureCanvasAgg, "draw_idle", lambda self: None):
        verify_gui()
    verify_interactive_backend()
    verify_setup()
    verify_sources()
    REPORT["elapsed_seconds"] = round(time.monotonic() - started, 2)
    (CHECKS / "verification.json").write_text(json.dumps(REPORT, indent=2) + "\n", encoding="utf-8")
    note(json.dumps(REPORT, indent=2))
