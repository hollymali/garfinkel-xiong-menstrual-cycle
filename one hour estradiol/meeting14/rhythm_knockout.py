"""Run mean-preserving forcing ablations, then clamp each feedback loop.

Run: python meeting14/rhythm_knockout.py
Uses the sinusoidal baseline and unchanged 1.5-second Euler equations.
"""
from pathlib import Path
import csv
import json
from rhythm_power import MODEL as reference_solver
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import rhythm_knockout_model as model

HERE = Path(__file__).resolve().parent
PERIODS = np.array([1, 2, 4, 8, 12, 24])
LABELS = ['Baseline', 'Constant SCN', 'Constant sleep', 'Both constant',
          'Both + R clamped', 'Both + N clamped', 'Both + R,N clamped']
COLORS = ['#2879b0', '#d17b22', '#7b4ab5', '#14947b', '#dc5573', '#6c6c6c', '#151515']


def run(options, warm=96., output=73., step=model.STEP_H):
    trace = model.simulate_endocrine(warmup_h=warm, output_h=output,
                                    step_h=step, **model.REFERENCE, **options)
    assert all(np.isfinite(v).all() for v in trace.values())
    return trace


def samples(trace, warm=96., step=model.STEP_H, count=618):
    first = round((warm + 1) / step)
    stride = round((7 / 60) / step)
    return {k: trace[k][first::stride][:count] for k in ['E2', 'LH', 'N', 'R', 'phi']}


def spectrum(e2):
    frequency = np.fft.rfftfreq(len(e2), 7 / 60)
    periods = np.r_[np.inf, 1 / frequency[1:]]
    power = abs(np.fft.rfft(e2)) ** 2
    bands = np.array([power[(periods >= .95*p) & (periods <= 1.05*p)].sum()
                      for p in PERIODS])
    return periods, power, bands


def main():
    options = [{}, {'constant_scn': True}, {'constant_sleep': True},
               {'constant_scn': True, 'constant_sleep': True}]
    traces, sampled = [], []
    for i in range(4):
        trace = run(options[i])
        traces.append(trace)
        sampled.append(samples(trace))
        print('Finished ' + LABELS[i], flush=True)
    start_h = model.INITIAL_CLOCK_H + model.WARMUP_H + 1
    first = round((start_h - model.INITIAL_CLOCK_H) / model.STEP_H)
    # Continuous-time means over precisely 72 hours; exclude endpoint.
    r_mean = float(traces[3]['R'][first:-1].mean())
    n_mean = float(traces[3]['N'][first:-1].mean())
    for clamp in [{'clamp_r': r_mean}, {'clamp_n': n_mean},
                  {'clamp_r': r_mean, 'clamp_n': n_mean}]:
        options.append(dict(constant_scn=True, constant_sleep=True, **clamp))
        trace = run(options[-1])
        traces.append(trace)
        sampled.append(samples(trace))
        print('Finished ' + LABELS[len(traces)-1], flush=True)

    # Check that the clock coordinate preserves the original trajectory.
    reference = reference_solver.simulate_endocrine(warmup_h=0, output_h=6, **reference_solver.REFERENCE)
    check = run({}, warm=0, output=6)
    np.testing.assert_array_equal(check['time_h'], reference['time_h'] + model.INITIAL_CLOCK_H)
    for key in ['E2', 'LH', 'N', 'R', 'phi']:
        np.testing.assert_array_equal(check[key], reference[key])

    powers = np.array([spectrum(s['E2'])[2] for s in sampled])
    periods, _, _ = spectrum(sampled[0]['E2'])
    full = np.array([spectrum(s['E2'])[1] for s in sampled])
    with (HERE/'rhythm_knockout_power.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['condition', 'period_h', 'raw_fft_squared', 'percent_of_baseline'])
        for i, label in enumerate(LABELS):
            for j, p in enumerate(PERIODS):
                w.writerow([label, p, powers[i,j], 100*powers[i,j]/powers[0,j]])
    with (HERE/'rhythm_knockout_summary.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['condition', 'mean_E2', 'min_E2', 'max_E2', 'mean_LH',
                    'mean_pulse_period_h', 'dominant_period_0.5_to_3h'])
        for label, trace, s, power in zip(LABELS, traces, sampled, full):
            region = (periods >= .5) & (periods <= 3)
            pulse_times = trace['time_h'][1:][np.diff(np.floor(trace['phi'])) > 0]
            pulse_times = pulse_times[pulse_times >= start_h]
            w.writerow([label, s['E2'].mean(), s['E2'].min(), s['E2'].max(),
                        s['LH'].mean(), np.diff(pulse_times).mean(),
                        periods[region][np.argmax(power[region])]])
    np.savez_compressed(HERE/'rhythm_knockout.npz', labels=LABELS,
                        hours_from_0800=np.arange(618)*7/60, periods_h=periods,
                        power=full, band_power=powers, options=json.dumps(options),
                        parameters=json.dumps(model.REFERENCE),
                        **{k: np.array([s[k] for s in sampled]) for k in sampled[0]})
    np.savetxt(HERE/'rhythm_knockout_samples.csv',
               np.column_stack([np.arange(618)*7/60, *[s['E2'] for s in sampled]]),
               delimiter=',', comments='', header='hours_from_0800,'+','.join(LABELS))

    from plot_rhythm_knockout import main as redraw_figures
    redraw_figures()

    # Longer stationary windows distinguish a persistent oscillation from transients/leakage.
    long_results = []
    for i in [3,4,5,6]:
        trace = run(options[i], warm=240, output=169)
        s = samples(trace, warm=240, count=1440)
        per, powr, _ = spectrum(s['E2'])
        keep = (per >= .5) & (per <= 3)
        peak = float(per[keep][np.argmax(powr[keep])])
        long_results.append(dict(condition=LABELS[i], peak_h=peak,
                                 mean_e2=float(s['E2'].mean())))
        print('Long-window check:', LABELS[i], peak, flush=True)
    metadata = dict(scn_mean=156, sleep_mean=(16+8*1.55)/24, clamp_r=r_mean,
                    clamp_n=n_mean, long_window_checks=long_results,
                    original_baseline_check='bitwise identical for all five states over 6 h')
    (HERE/'rhythm_knockout_checks.json').write_text(json.dumps(metadata, indent=2))
    print(json.dumps(metadata, indent=2), flush=True)


if __name__ == '__main__':
    main()
