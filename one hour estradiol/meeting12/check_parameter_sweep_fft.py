"""Check FFT compatibility, clock alignment, and live parameter updates headlessly."""
from pathlib import Path
import sys
import time
import inspect

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "meeting12"))
import parameter_sweep as sweep
from model import simulate_e2

# Verify the parameterized solver against the independent current fixed model.
signature = inspect.signature(sweep.MODEL.simulate_endocrine)
for key, value in sweep.REFERENCE.items():
    assert signature.parameters[key].default == value, key
baseline_time, baseline_e2 = simulate_e2()
raw = sweep.MODEL.simulate_endocrine(output_h=2, warmup_h=0, **sweep.REFERENCE)
fast = sweep.MODEL.simulate_retained(sweep.REFERENCE, warm=0, output=2)
for key in ("LH", "E2"):
    np.testing.assert_allclose(fast[key], raw[key], rtol=1e-9, atol=1e-9)
assert raw["E2"][0] == 19

# The heatmap's feedback exponent must leave the N-to-pulse maps at 2.36.
for inhibition, feedback in ((1., 1.), (8., 5.)):
    parameters = dict(sweep.REFERENCE, inhibition_exponent=inhibition,
                      e2_feedback_exponent=feedback)
    raw = sweep.MODEL.simulate_endocrine(output_h=2, warmup_h=0, **parameters)
    fast = sweep.MODEL.simulate_retained(parameters, warm=0, output=2)
    for key in ("LH", "E2"):
        np.testing.assert_allclose(fast[key], raw[key], rtol=1e-9, atol=1e-9)
    expected_n = 30.2**feedback / (30.2**feedback + 19**feedback)
    np.testing.assert_allclose(raw["N"][0], expected_n)
    drive = expected_n**2.36 / (1 + expected_n**2.36)
    np.testing.assert_allclose(raw["phi"][1],
        60*sweep.MODEL.STEP_H / (76.73 - (76.73-67.5)*drive))
    i = 100
    target = 30.2**feedback / (30.2**feedback + raw["E2"][i]**feedback)
    np.testing.assert_allclose(raw["N"][i+1],
        raw["N"][i] + sweep.MODEL.STEP_H*(target-raw["N"][i]))
print("Independent E2 feedback, fixed N pulse maps, and solver parity passed.", flush=True)

# Independent pulse maps must leave E2 feedback fixed and use their own powers.
for amplitude_h, period_h in ((1., 5.), (5., 1.)):
    parameters = dict(sweep.REFERENCE, e2_feedback_exponent=2.36,
                      n_amplitude_exponent=amplitude_h, n_period_exponent=period_h)
    raw = sweep.MODEL.simulate_endocrine(output_h=3, warmup_h=0, **parameters)
    fast = sweep.MODEL.simulate_retained(parameters, warm=0, output=3)
    for key in ("LH", "E2"):
        np.testing.assert_allclose(fast[key], raw[key], rtol=1e-9, atol=1e-9)
    n0 = 30.2**2.36 / (30.2**2.36 + 19**2.36)
    np.testing.assert_allclose(raw["N"][0], n0)
    drive = n0**period_h / (1 + n0**period_h)
    np.testing.assert_allclose(raw["phi"][1],
        60*sweep.MODEL.STEP_H / (76.73 - (76.73-67.5)*drive))
    i = np.flatnonzero(np.diff(np.floor(raw["phi"])) > 0)[0]
    n = raw["N"][i]
    scn = (277+35)/2 + (277-35)/2*np.cos(2*np.pi*(raw["time_h"][i]%24-16.8)/24)
    expected = (raw["GnRH"][i]*(1-sweep.MODEL.STEP_H*60*np.log(2)/4.09)
                + n**amplitude_h/(1+n**amplitude_h)*scn)
    np.testing.assert_allclose(raw["GnRH"][i+1], expected, rtol=1e-12)
print("Independent amplitude/period Hill maps and solver parity passed.", flush=True)

# Compare the numerical convention with compare.py's direct magnitude squared.
day_hours, day_e2 = sweep.load_licinio()
reference = np.interp(sweep.FFT_HOURS, day_hours, day_e2, period=24)
signals = [reference, np.ones(len(reference)),
           20 + .2 * sweep.FFT_HOURS + 5 * np.sin(2 * np.pi * sweep.FFT_HOURS)]
for signal in signals:
    expected = np.abs(np.fft.rfft(signal)[1:-1]) ** 2
    np.testing.assert_allclose(sweep.fft_power(signal), expected, rtol=1e-10, atol=1e-10)
period, power = sweep.fft_spectrum(signals[-1])
assert abs(period[np.argmax(power)] - 1) < .02
print("FFT uses direct magnitude squared with no mean subtraction and detects the 1-hour signal.", flush=True)

# Exact-bin signals independently check all six heatmap powers, with no /N.
frequency = np.fft.rfftfreq(len(sweep.FFT_HOURS), d=sweep.FFT_STEP_H)[1:-1]
bins = np.abs(frequency[:, None] - 1/np.array([1., 2., 4., 8., 12., 24.])).argmin(axis=0)
amplitude = np.array([2., 3., 4., 5., 6., 7.])
signal = 20 + (amplitude*np.sin(
    2*np.pi*sweep.FFT_HOURS[:, None]*frequency[bins])).sum(axis=1)
np.testing.assert_allclose(sweep.fft_power(signal)[bins],
                           (len(signal)*amplitude/2)**2, rtol=1e-12)
print("All six heatmap periods return the expected unscaled FFT power.", flush=True)

explorer = sweep.ParameterExplorer(plt)
explorer.timer.stop()

def finish():
    deadline = time.monotonic() + 90
    while explorer.pending is not None or explorer.future is not None:
        assert time.monotonic() < deadline, "Live plot update timed out"
        explorer.poll()
        time.sleep(.01)
    assert explorer.result is not None, explorer.status.get_text()
    assert explorer.result["parameters"] == explorer.parameters

try:
    finish()
    assert plt.get_fignums() == [explorer.figure.number]
    assert all(axis.figure is explorer.figure for axis in explorer.fft_axes.values())
    trace = explorer.result["trace"]
    expected_e2 = np.interp(trace["time_h"], baseline_time, baseline_e2)
    np.testing.assert_allclose(trace["E2"], expected_e2, rtol=1e-7, atol=1e-7)
    print("Current defaults match meeting12/model.py; Python and Windows solvers agree.", flush=True)
    # The digitized zero-hour point belongs at 08:00, one hour into this view.
    x, y = explorer.licinio_line.get_data()
    for day in range(3):
        for index in (0, 60, 120):
            position = np.flatnonzero(np.isclose(x, 1 + 24 * day + day_hours[index]))
            if len(position):
                np.testing.assert_allclose(y[position[0]], day_e2[index])
    assert (x[0], x[-1]) == (0., 72.)
    assert explorer.axes[0].get_ylim() == (0., 60.)
    assert explorer.result["trace"]["time_h"][-1] >= sweep.VIEW_START + 73
    reference_lines = {name: axis.lines[0].get_ydata().copy()
                       for name, axis in explorer.fft_axes.items()}
    original = explorer.fft_lines["full"].get_ydata().copy()
    explorer.sliders["constant_inflow"].set_val(6.5)
    finish()
    assert not np.allclose(original, explorer.fft_lines["full"].get_ydata())
    for name, axis in explorer.fft_axes.items():
        np.testing.assert_array_equal(reference_lines[name], axis.lines[0].get_ydata())
        assert axis.lines[0].get_zorder() < explorer.fft_lines[name].get_zorder()
        highest = max(np.max(line.get_ydata()) for line in axis.lines)
        assert axis.get_ylim()[1] > highest
        assert axis.get_ylim()[0] == 0
    for group in sweep.GROUPS:
        explorer.change_group(group)
        explorer.figure.canvas.draw()
    explorer.change_group("Literature grounded")
    explorer.textboxes["scn_phase"].set_val("23:48")
    finish()
    assert np.isclose(explorer.parameters["scn_phase"], 16.8)
    explorer.change_group("E2 Constants")
    explorer.boundary_buttons["constant_inflow", "low"]._observers.process("clicked", None)
    finish()
    assert explorer.parameters["constant_inflow"] == explorer.sliders["constant_inflow"].valmin
    explorer.reset()
    finish()
    np.testing.assert_allclose(explorer.fft_lines["full"].get_ydata(), original)
    explorer.change_group("E2 Constants")
    explorer.figure.savefig(root / "meeting12/parameter_sweep.png", dpi=130)
    print("Single window, clock alignment, gray reference, live FFT, reset, all tabs, endpoints, and y limits passed.", flush=True)
finally:
    explorer.close()
    plt.close(explorer.figure)
    assert not plt.get_fignums()
