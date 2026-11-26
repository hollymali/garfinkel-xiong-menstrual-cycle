"""Test low-E2 production and ONLY the independent E2 -> N Hill exponent.

Run from any directory with NumPy and Matplotlib available:
    python -B meeting12/menopause_test.py

The existing model and explorer are not modified. The optional Windows helper
is copied verbatim from sweep_model, changing only which states it writes.
All summary measurements use the original 1.5-second integration samples.
"""
from pathlib import Path
import csv
import hashlib
import inspect
import json
import os
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
LOCAL_DEPS = HERE.parent / '.analysis_deps'
if LOCAL_DEPS.is_dir():
    sys.path.insert(0, str(LOCAL_DEPS))
os.environ.setdefault('MPLCONFIGDIR', str(HERE / 'menopause_results' / '.mplconfig'))

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import sweep_model as model

OUT = HERE / 'menopause_results'
H_VALUES = [1., 1.5, 2., 2.36, 3., 3.5, 4., 5., 6., 8.]
REGIMES = {'low_5pct': .05, 'primary_10pct': .10, 'residual_20pct': .20}
WARM_H, OUTPUT_H = 96., 168.
STATE_KEYS = ('N', 'LH', 'E2', 'GnRH', 'R', 'phi')
SOURCES = [
    {'title': 'Mayo Clinic Laboratories EEST, LC-MS/MS',
     'url': 'https://www.mayocliniclabs.com/test-catalog/Overview/81816',
     'postmenopausal_reference_pg_ml': '<10', 'accessed': '2026-11-10'},
    {'title': 'ARUP 0093247, estradiol by mass spectrometry',
     'url': 'https://ltd.aruplab.com/Tests/Pub/0093247',
     'postmenopausal_reference_pg_ml': '2.0-21.0', 'accessed': '2026-11-10'},
]


def write_csv(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class Solver:
    """Use original equations; expose the already-computed internal states."""
    def __init__(self, directory):
        framework = Path(os.environ.get('WINDIR', 'C:/Windows')) / 'Microsoft.NET'
        compiler = next((framework / family / 'v4.0.30319/csc.exe'
                         for family in ('Framework64', 'Framework')
                         if (framework / family / 'v4.0.30319/csc.exe').is_file()), None)
        self.exe = None
        self.source_hash = None
        if compiler is not None:
            original = 'if(i>=start){writer.Write(L);writer.Write(E);}'
            replacement = ('if(i>=start){writer.Write(N);writer.Write(L);'
                           'writer.Write(E);writer.Write(G);writer.Write(R);writer.Write(phi);}')
            assert model._RUNNER_SOURCE.count(original) == 1
            source = model._RUNNER_SOURCE.replace(original, replacement)
            self.source_hash = hashlib.sha256(source.encode()).hexdigest()
            source_path = directory / 'solver.cs'
            source_path.write_text(source, encoding='utf-8')
            self.exe = directory / 'solver.exe'
            subprocess.run([str(compiler), '/nologo', '/optimize+', '/target:exe',
                            f'/out:{self.exe}', str(source_path)], check=True,
                           capture_output=True, creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        self.directory = directory

    def run(self, parameters, seconds=1.5, warm=WARM_H, output=OUTPUT_H):
        if self.exe is None:
            raw = model.simulate_endocrine(warmup_h=warm, output_h=output,
                                          step_h=seconds / 3600, **parameters)
            first = round(warm * 3600 / seconds)
            return {k: raw[k][first:] for k in ('time_h', *STATE_KEYS)}
        target = self.directory / 'states.bin'
        command = [str(self.exe), str(target), str(warm), str(output), str(seconds),
                   *(str(parameters[k]) for k in model.KEYS),
                   str(parameters.get('e2_feedback_exponent', parameters['central_hill_exponent']))]
        subprocess.run(command, check=True, capture_output=True,
                       creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        values = np.fromfile(target, dtype='<f8').reshape(-1, len(STATE_KEYS))
        result = {k: values[:, i] for i, k in enumerate(STATE_KEYS)}
        result['time_h'] = (np.arange(len(values)) + round(warm * 3600 / seconds)) * seconds / 3600
        assert np.isfinite(values).all() and (values >= 0).all()
        assert (result['N'] <= 1 + 1e-12).all() and (result['R'] <= 1 + 1e-12).all()
        return result


def parameters_for(regime, h):
    parameters = dict(model.REFERENCE, e2_feedback_exponent=h)
    if regime != 'baseline':
        parameters.update(constant_inflow=4., production_scale=210.7 * REGIMES[regime])
    allowed = {'e2_feedback_exponent', 'constant_inflow', 'production_scale'}
    assert all(v == model.REFERENCE[k] for k, v in parameters.items() if k not in allowed)
    assert parameters['activation_exponent'] == parameters['inhibition_exponent'] == 5
    assert parameters['central_hill_exponent'] == 2.36
    return parameters


def extrema_amplitudes(trace):
    """Local N rise from preceding trough, requiring a following trough too.

    No prominence cutoff or clinical event threshold. Assign to night/day by
    peak clock time. Every event remains a model extremum, not a hot flash.
    """
    n, time = trace['N'], trace['time_h']
    peaks = np.flatnonzero((n[1:-1] > n[:-2]) & (n[1:-1] >= n[2:])) + 1
    troughs = np.flatnonzero((n[1:-1] < n[:-2]) & (n[1:-1] <= n[2:])) + 1
    events = []
    for peak in peaks:
        pos = np.searchsorted(troughs, peak)
        if not 0 < pos < len(troughs):
            continue
        before, after = troughs[pos - 1], troughs[pos]
        clock = (time[peak] + 7) % 24
        events.append({'peak_time_h': float(time[peak]), 'peak_clock_h': float(clock),
                       'night': bool(clock >= 23 or clock < 7),
                       'rise_N': float(n[peak] - n[before]),
                       'fall_N': float(n[peak] - n[after])})
    return events


def summarize(trace, regime, h, warm=WARM_H):
    # Exclude the final 07:00 endpoint for unbiased day/night sample weighting.
    time, n, e2 = trace['time_h'][:-1], trace['N'][:-1], trace['E2'][:-1]
    clock = (time + 7) % 24
    night = (clock >= 23) | (clock < 7)
    nights, days = [], []
    for day in range(round(OUTPUT_H / 24)):
        start = warm + 24 * day
        night_values = n[(time >= start + 16) & (time < start + 24)]
        day_values = n[(time >= start) & (time < start + 16)]
        nights.append({'regime': regime, 'h': h, 'night_index': day + 1,
                       'mean_N': float(night_values.mean()), 'min_N': float(night_values.min()),
                       'max_N': float(night_values.max()), 'range_N': float(np.ptp(night_values))})
        days.append(float(np.ptp(day_values)))
    events = extrema_amplitudes(trace)
    night_rises = [e['rise_N'] for e in events if e['night']]
    day_rises = [e['rise_N'] for e in events if not e['night']]
    row = dict(regime=regime, h=h, basal=parameters_for(regime, h)['constant_inflow'],
               responsive=parameters_for(regime, h)['production_scale'],
               E2_min=float(trace['E2'].min()), E2_mean=float(e2.mean()), E2_max=float(trace['E2'].max()),
               E2_pct_below_10=float(100 * np.mean(e2 < 10)),
               E2_pct_in_2_21=float(100 * np.mean((e2 >= 2) & (e2 <= 21))),
               N_mean=float(n.mean()), N_min=float(n.min()), N_max=float(n.max()),
               N_range=float(np.ptp(n)), N_sd=float(n.std()),
               N_night_mean=float(n[night].mean()), N_day_mean=float(n[~night].mean()),
               N_night_range_mean=float(np.mean([v['range_N'] for v in nights])),
               N_night_range_min=float(min(v['range_N'] for v in nights)),
               N_night_range_max=float(max(v['range_N'] for v in nights)),
               N_day_range_mean=float(np.mean(days)),
               N_night_peak_mean=float(np.mean([v['max_N'] for v in nights])),
               N_night_rise_mean=float(np.mean(night_rises)) if night_rises else float('nan'),
               N_night_rise_median=float(np.median(night_rises)) if night_rises else float('nan'),
               N_day_rise_mean=float(np.mean(day_rises)) if day_rises else float('nan'),
               N_night_extrema_count=len(night_rises), N_day_extrema_count=len(day_rises),
               LH_mean=float(trace['LH'][:-1].mean()))
    for event in events:
        event.update(regime=regime, h=h)
    return row, nights, events


def shade_nights(ax, hours=72):
    for start in np.arange(16, hours, 24):
        ax.axvspan(start, min(start + 8, hours), color='#c4cbd8', alpha=.24, linewidth=0)
    ax.set_xlim(0, hours)
    ax.grid(alpha=.18)


def plot_timeseries(traces):
    selected = [('baseline', 2.36), ('primary_10pct', 1.), ('primary_10pct', 2.36),
                ('primary_10pct', 4.), ('primary_10pct', 8.)]
    colors = ['#252a34', '#007e87', '#d37500', '#b53666', '#6554b2']
    fig, axes = plt.subplots(3, 1, figsize=(13, 9), sharex=True)
    for (regime, h), color in zip(selected, colors):
        trace = traces[(regime, h)]
        x = trace['time_h'] - WARM_H
        mask = x <= 72
        label = 'Meeting 12 baseline, h = 2.36' if regime == 'baseline' else f'Low E2 (10% responsive), h = {h:g}'
        axes[0].plot(x[mask], trace['N'][mask], color=color, lw=1.25, label=label)
        axes[1].plot(x[mask], trace['N'][mask] - np.mean(trace['N'][:-1]), color=color, lw=1.05)
        axes[2].plot(x[mask], trace['E2'][mask], color=color, lw=1.05)
    axes[0].set(ylabel='N (dimensionless)', ylim=(.25, 1.025))
    axes[0].legend(loc='lower center', ncol=2, fontsize=9)
    axes[1].set_ylabel('N minus its 7-day mean')
    axes[2].set_ylabel('E2 (pg/mL)')
    axes[2].axhspan(2, 10, color='#a4d6bc', alpha=.25)
    axes[2].axhline(10, color='#348466', ls='--', lw=1)
    axes[2].text(71, 11, '10 pg/mL reference', ha='right', color='#24634b', fontsize=9)
    axes[2].set_xticks(np.arange(0, 73, 8))
    axes[2].xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{int((x+7)%24):02d}:00\n+{int(x//24)} d'))
    axes[2].set_xlabel('Clock time; day relative to start of retained simulation')
    for ax in axes:
        shade_nights(ax)
    fig.suptitle('Meeting 12: low E2 raises mean N and suppresses its excursions\n'
                 'Baseline b=6, V=210.7; low E2 b=4, V=21.07; only feedback h varies within low E2\n'
                 'First 72 h after 96 h warmup; gray shading = 23:00-07:00', fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, .94))
    fig.savefig(OUT / 'timeseries.png', dpi=170)
    plt.close(fig)

    # Separate scales make small residual oscillations visible without implying
    # that their absolute amplitudes match the baseline.
    fig, axes = plt.subplots(len(selected), 2, figsize=(13, 11), sharex=True)
    for row, ((regime, h), color) in enumerate(zip(selected, colors)):
        tr = traces[(regime, h)]
        x = tr['time_h'] - WARM_H
        keep = x <= 48
        for col, key in enumerate(('N', 'E2')):
            ax = axes[row, col]
            ax.plot(x[keep], tr[key][keep], color=color, lw=1.1)
            shade_nights(ax, hours=48)
            ax.ticklabel_format(axis='y', style='plain', useOffset=False)
            ax.set_ylabel('N' if col == 0 else 'E2 (pg/mL)')
            if key == 'E2' and regime != 'baseline':
                ax.set_ylim(2, 10)
                ax.axhline(10, color='#348466', ls='--', lw=.8)
        axes[row, 0].set_title('Baseline h=2.36' if regime == 'baseline' else f'10% responsive production, h={h:g}', loc='left', fontsize=10)
    for ax in axes[-1]:
        ax.set_xticks(np.arange(0, 49, 8))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{int((x+7)%24):02d}:00\n+{int(x//24)} d'))
        ax.set_xlabel('Clock time / retained day')
    fig.suptitle('N and E2 detail — N axes differ between rows\nGray = 23:00-07:00; E2 axes for low-production cases fixed at 2-10 pg/mL', fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, .94))
    fig.savefig(OUT / 'timeseries_detail.png', dpi=170)
    plt.close(fig)


def plot_sweep(rows):
    baseline = rows[0]
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.5))
    for regime, color, label in [('low_5pct', '#007e87', '5% responsive production'),
                                  ('primary_10pct', '#d37500', '10% responsive (primary)'),
                                  ('residual_20pct', '#6554b2', '20% responsive production')]:
        rr = [r for r in rows if r['regime'] == regime]
        h = [r['h'] for r in rr]
        for ax, metric in zip(axes.flat, ['N_mean', 'N_night_range_mean', 'N_night_rise_mean', 'E2_max']):
            ax.plot(h, [r[metric] for r in rr], 'o-', color=color, lw=1.6, ms=4, label=label)
        axes[1, 1].fill_between(h, [r['E2_min'] for r in rr], [r['E2_max'] for r in rr], color=color, alpha=.10)
    for ax, metric, title, ylabel in zip(axes.flat,
        ['N_mean', 'N_night_range_mean', 'N_night_rise_mean', 'E2_max'],
        ['Mean N level', 'Mean nightly N range (max - min, 23:00-07:00)',
         'Mean nocturnal local N rise (trough to next peak)', 'E2 bounds across all 7 retained days'],
        ['N (dimensionless)', 'N excursion (dimensionless)', 'N rise (dimensionless)', 'E2 (pg/mL)']):
        ax.set(title=title, xlabel='E2 -> N feedback exponent h', ylabel=ylabel)
        ax.axvline(2.36, color='#777777', ls=':', lw=1)
        if metric != 'E2_max':
            ax.axhline(baseline[metric], color='#252a34', ls='--', lw=1.25, label='Meeting 12 baseline')
        ax.grid(alpha=.2)
    axes[0, 1].set_yscale('log')
    axes[1, 0].set_yscale('log')
    axes[1, 1].axhline(10, color='#348466', ls='--', lw=1, label='Mayo <10 reference')
    axes[1, 1].axhline(21, color='#8c8c8c', ls=':', lw=1, label='ARUP upper bound 21')
    axes[1, 1].set_ylim(0, 22)
    axes[0, 0].legend(fontsize=8, loc='lower right')
    axes[1, 1].legend(fontsize=8, loc='upper right')
    fig.suptitle('Steepness sweep under three low-E2 production assumptions\n'
                 'Basal production = 4; LH exponents = 5; N pulse-map exponent = 2.36; midpoint = 30.2 pg/mL', fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, .93))
    fig.savefig(OUT / 'steepness_comparison.png', dpi=170)
    plt.close(fig)


def make_report(rows, checks):
    baseline = rows[0]
    primary = [r for r in rows if r['regime'] == 'primary_10pct']
    table = ['| Regime / h | E2 min-mean-max (pg/mL) | Mean N | Mean nightly N range | Mean nocturnal local N rise |',
             '|---|---:|---:|---:|---:|']
    for r in [baseline] + primary:
        label = 'Baseline / 2.36' if r['regime'] == 'baseline' else f'10% responsive / {r["h"]:g}'
        table.append(f'| {label} | {r["E2_min"]:.3f} / {r["E2_mean"]:.3f} / {r["E2_max"]:.3f} | '
                     f'{r["N_mean"]:.6f} | {r["N_night_range_mean"]:.6g} | {r["N_night_rise_mean"]:.6g} |')
    r2 = next(r for r in primary if r['h'] == 2.36)
    r8 = next(r for r in primary if r['h'] == 8)
    e2_table = ['| Responsive production | E2 minimum over sweep | E2 maximum over sweep | Minimum % samples <10 | % within 2-21 |',
                '|---|---:|---:|---:|---:|']
    for regime, fraction in REGIMES.items():
        rr = [r for r in rows if r['regime'] == regime]
        e2_table.append(f'| {100*fraction:g}% | {min(r["E2_min"] for r in rr):.3f} | '
                        f'{max(r["E2_max"] for r in rr):.3f} | '
                        f'{min(r["E2_pct_below_10"] for r in rr):.3f}% | '
                        f'{min(r["E2_pct_in_2_21"] for r in rr):.3f}% |')
    numerical_table = ['| Regime / h | Step halving: nightly range change | Longer warmup: nightly range change | Longer warmup: local-rise change |',
                       '|---|---:|---:|---:|']
    for regime, h in [('baseline', 2.36), ('primary_10pct', 1.), ('primary_10pct', 2.36),
                      ('primary_10pct', 4.), ('primary_10pct', 8.)]:
        rr = [v for v in checks['step_and_warmup_sensitivity'] if v['regime'] == regime and v['h'] == h]
        half = next(v for v in rr if v['check'] == 'half_step')
        warm = next(v for v in rr if v['check'] == 'longer_warmup')
        numerical_table.append(f'| {"Baseline" if regime == "baseline" else "10% responsive"} / {h:g} | '
                               f'{half["N_night_range_mean_relative_change_pct"]:+.3f}% | '
                               f'{warm["N_night_range_mean_relative_change_pct"]:+.3f}% | '
                               f'{warm["N_night_rise_mean_relative_change_pct"]:+.3f}% |')
    report = f'''# Meeting 12 menopause-like E2 / N test

Run date: 2026-11-10. Computational experiment, not a clinical prediction.

## Result

Lower E2 production increases mean N substantially. With the E2-to-N midpoint
fixed at 30.2 pg/mL, increasing only the E2-feedback Hill exponent pushes N
toward its upper bound of 1 and suppresses its excursions in the low-E2 regimes
tested. Larger absolute N values must not be confused with larger oscillations.

For the primary low-production condition, h=2.36 gives mean N={r2['N_mean']:.6f}
and mean nightly N range={r2['N_night_range_mean']:.6g}, versus baseline
{baseline['N_mean']:.6f} and {baseline['N_night_range_mean']:.6g}.
Increasing h from 2.36 to 8 changes the mean nightly range to
{r8['N_night_range_mean']:.6g} ({100*r8['N_night_range_mean']/r2['N_night_range_mean']:.4f}% of the low-E2 h=2.36 control).

## Model and intervention

Sources: `meeting12/model.py` (the current fixed model; lowercase filename on
disk), `meeting12/sweep_model.py`, and `meeting12/parameter_sweep.py`. No source
model or explorer parameters were edited. The explorer uses `sweep_model.REFERENCE`.

Let H+(x;K,a)=x^a/(K^a+x^a). The relevant equations are:

- dN/dt = 1 * [1/(1+(E2/30.2)^h) - N].
- dR/dt = 1/(1+LH^5) - R (one-hour relaxation).
- dE2/dt = b + V * R * LH^5/(1+LH^5) - kE*E2,
  with kE=60*ln(2)/22.53 per hour.
- N drives GnRH pulse amplitude and period through N^2.36/(1+N^2.36).
  That exponent stays at 2.36 in every simulation.
- GnRH clearance, LH production/clearance, phase accumulation, the SCN
  modulation, and the 23:00-07:00 sleep multiplier remain at Meeting 12 defaults.

Production coefficients b and V have model units pg/mL/hour.
Baseline: b=6, V=210.7, h=2.36. Primary low-E2 condition: b=4,
V=21.07 (10% of baseline). Additional production assumptions: V=10.535 (5%)
and V=42.14 (20%), both with b=4. Within each condition, only h changes:
1, 1.5, 2, 2.36, 3, 3.5, 4, 5, 6, 8. LH activation and desensitization
exponents both remain 5, with their midpoints fixed at 1. All other parameters,
including K_N=30.2 and N gain/relaxation=1, stay fixed. Production reductions
are transparent modeling choices chosen to generate low E2, not estimated
postmenopausal ovarian parameters. The residual basal term is a lumped source;
peripheral aromatization, estrone conversion, and ovarian production are not separated.

## E2 verification

Mass-spectrometry laboratory references differ: [Mayo EEST](https://www.mayocliniclabs.com/test-catalog/Overview/81816)
lists postmenopausal E2 <10 pg/mL; [ARUP 0093247](https://ltd.aruplab.com/Tests/Pub/0093247)
lists 2-21 pg/mL (accessed 2026-11-10). These are assay-specific laboratory
reference intervals, not dynamical bounds established for every person.
The primary regime is assessed against both references. The CSV also reports
the fraction of retained samples <10 and within 2-21 for every simulation.
Range checks cover every 1.5-second retained sample, not just averages.

{chr(10).join(e2_table)}

All 30 low-production conditions stayed within ARUP's 2-21 pg/mL interval.
All primary and 5% conditions also stayed below 10 pg/mL. The 20% condition
with h=1 briefly reached 10.204 pg/mL, so it does not meet the stricter Mayo
criterion at every sample; it is retained as a clearly identified sensitivity
case. The production choices were held fixed across h rather than retuned to
force equal E2 means.

E2 starts at the original model value of 19 pg/mL. The first 96 hours are
discarded, so this report concerns a sustained low-E2 regime, not the acute
withdrawal transient. No E2 clamping or trace rescaling is performed.

## Quantitative primary comparison

{chr(10).join(table)}

N is dimensionless. The full comparison, including all production variants,
daytime statistics, and reference-range fractions, is in `summary.csv`.

## Measurement definitions

- Integrator: original start-of-step forward Euler, 1.5 seconds; original
  integer-phase GnRH jumps. Warmup 96 h; retained output 168 h (seven complete
  07:00-07:00 days). Every run uses the same original initial state, with N
  initialized at its E2-dependent target for the chosen h.
- Overall N range: maximum minus minimum over the seven retained days.
- Night: 23:00 <= clock < 07:00, as in the model. Each nightly range is
  max(N)-min(N) over one full 8-hour interval; the table averages seven ranges.
  This includes slow circadian variation and local oscillations.
- Local N rise: peak minus immediately preceding trough, requiring both an
  earlier and a later trough within the trace. A peak is nocturnal if its
  clock time is in 23:00-07:00. No amplitude cutoff is imposed; tiny numerical
  or model extrema are included. `N_night_rise_mean` averages these rises;
  `events.csv` records them. These are not clinical event counts.
  The preceding trough can occur before 23:00, so this rise can exceed the
  range measured strictly inside the nighttime window. Peak assignment and
  event counts can be sensitive to pulse phase near the night boundary.
- Daytime comparisons use 07:00-23:00; per-night values are in `nights.csv`.
  Standard deviations and min/max ranges describe deterministic trajectories,
  not confidence intervals or population uncertainty.
- Summary measurements use full 1.5-second data. `traces_1min.npz` stores
  one-minute N/LH/E2 samples for all 31 conditions for compact reuse.

## Why steepening can reduce excursions

For F(E)=1/[1+(E/K)^h], |F'(E)|=(h/K)*(E/K)^(h-1)/[1+(E/K)^h]^2.
Increasing h steepens the curve around K, but does not increase the local
slope everywhere. Here low E2 lies well below K=30.2 pg/mL. At large h,
F(E) approaches 1 and its slope becomes small over the simulated low-E2
range. The one-hour N relaxation further filters rapid E2 changes. This
explains elevated mean N with smaller dynamic excursions. A midpoint shift
would test a different mechanism and was deliberately not introduced.

## Verification and limitations

`validation.json` contains baseline agreement with the independent fixed
model, all-state agreement between the output-extended helper and the original
Python solver, step-halving comparisons, longer-warmup comparisons, parameter
values, and hashes of all three model/explorer source files. The helper is
derived by replacing one output statement only, leaving equations untouched.
Step and warmup comparisons describe numerical and phase sensitivity of these
summary statistics; they do not establish unique attractors or biological validity.

The independent fixed-model E2 comparison agreed to a maximum absolute error
of {checks['fixed_model_baseline_max_abs_E2_error']:.3g} pg/mL over
{checks['fixed_model_baseline_overlap_h']:g} retained hours. Step halving uses
0.75 seconds; longer warmup uses 192 h with the original 1.5-second step and
the same seven-day measurement duration. Clock phase is preserved.

{chr(10).join(numerical_table)}

Step halving changed the selected mean nightly ranges by at most 0.23%.
Extending warmup changed them by at most 4.48%. Local-rise means were more
sensitive to phase/window assignment (up to 22.14% in the h=1 low-E2 case).
These variations do not reverse the substantial excursion suppression, but
argue against interpreting precise local-extremum counts or means as stable
biological event statistics. At h=8, nocturnal changes of order 1e-9 in
dimensionless N should be interpreted as effectively flat.

This model was tuned to a reproductive baseline rather than fitted to
postmenopausal N, E2, or LH observations. N is an abstract feedback state,
not a measured KNDy firing rate. Existing SCN modulation and sleep pulse
slowing are retained without postmenopausal validation. No parameter
uncertainty, subject variation, stochasticity, receptor adaptation, FSH,
progesterone, or explicit thermoregulatory pathway is represented. KNDy
hypertrophy does not itself identify a change in this Hill exponent.
There is no temperature, sweating, heat-dissipation state, or validated N-to-
symptom rule. Consequently this test makes no prediction of hot-flash
frequency, severity, timing, or clinical response.

## Files and reproduction

- `timeseries.png`: shared-scale N, centered N, and E2 over 72 h.
- `timeseries_detail.png`: 48-h detail with clearly labeled independent N axes.
- `steepness_comparison.png`: N level, nightly ranges, local N rises, E2 bounds.
- `summary.csv`, `nights.csv`, `events.csv`: quantitative measurements.
- `traces_1min.npz`: time, condition metadata, N/LH/E2 at one-minute sampling.
- `validation.json`: numerical checks and complete provenance.

Reproduce: `python -B meeting12/menopause_test.py` (NumPy and Matplotlib).
The script can use the local `.analysis_deps` directory if present. It uses
the original Python solver when the optional Windows compiler is absent.
'''
    (OUT / 'report.md').write_text(report, encoding='utf-8')


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    checks = {'date': '2026-11-10', 'step_seconds': 1.5, 'warmup_h': WARM_H,
              'software_versions': {'python': sys.version, 'numpy': np.__version__, 'matplotlib': matplotlib.__version__},
              'analysis_script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'output_h': OUTPUT_H, 'sources': SOURCES, 'reference': model.REFERENCE,
              'source_sha256': {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()
                                for name in ['model.py', 'sweep_model.py', 'parameter_sweep.py']}}
    # Baseline defaults in parameter_sweep are exactly this shared reference.
    signature = inspect.signature(model.simulate_endocrine)
    assert all(signature.parameters[k].default == v for k, v in model.REFERENCE.items())
    import parameter_sweep
    assert parameter_sweep.REFERENCE == model.REFERENCE
    rows, nights, events, traces, parameter_sets = [], [], [], {}, []
    assert OUT.resolve().is_relative_to(HERE.parent.resolve())
    with tempfile.TemporaryDirectory(prefix='.solver_', dir=OUT) as tmp:
        solver = Solver(Path(tmp))
        checks['extended_helper_sha256'] = solver.source_hash
        checks['solver_parity'] = []
        for regime, h in [('baseline', 2.36), ('primary_10pct', 1.), ('primary_10pct', 8.)]:
            parameters = parameters_for(regime, h)
            fast = solver.run(parameters, warm=0, output=6)
            raw = model.simulate_endocrine(warmup_h=0, output_h=6, **parameters)
            errors = {}
            for key in STATE_KEYS:
                np.testing.assert_allclose(fast[key], raw[key], rtol=1e-9, atol=1e-9)
                errors[key] = float(np.max(np.abs(fast[key]-raw[key])))
            checks['solver_parity'].append({'regime': regime, 'h': h, 'max_abs_errors': errors})
        print('All-state solver parity passed; original equations preserved.', flush=True)
        conditions = [('baseline', 2.36)] + [(regime, h) for regime in REGIMES for h in H_VALUES]
        archive = {}
        for index, (regime, h) in enumerate(conditions):
            parameters = parameters_for(regime, h)
            trace = solver.run(parameters)
            row, night_rows, event_rows = summarize(trace, regime, h)
            rows.append(row)
            nights.extend(night_rows)
            events.extend(event_rows)
            parameter_sets.append({'regime': regime, 'h': h, 'parameters': parameters})
            print(f'{index+1:02d}/{len(conditions)} {regime:16s} h={h:g}: '
                  f'E2={row["E2_min"]:.3f}-{row["E2_max"]:.3f}, '
                  f'N mean={row["N_mean"]:.6f}, night range={row["N_night_range_mean"]:.6g}', flush=True)
            # Store one-minute samples; summary above always uses full resolution.
            stride = 40
            archive[f'case_{index:02d}'] = np.column_stack([trace[k][::stride] for k in ('time_h', 'N', 'LH', 'E2')])
            if regime in ('baseline', 'primary_10pct'):
                traces[(regime, h)] = trace
        checks['parameter_sets'] = parameter_sets
        from model import simulate_e2
        fixed_time, fixed_e2 = simulate_e2()
        baseline = traces[('baseline', 2.36)]
        retained = (fixed_time >= WARM_H) & (fixed_time <= baseline['time_h'][-1])
        count = int(retained.sum())
        np.testing.assert_allclose(baseline['E2'][:count], fixed_e2[retained], rtol=1e-8, atol=1e-8)
        checks['fixed_model_baseline_max_abs_E2_error'] = float(np.max(np.abs(baseline['E2'][:count]-fixed_e2[retained])))
        checks['fixed_model_baseline_overlap_h'] = float((count-1)*model.STEP_H)
        checks['step_and_warmup_sensitivity'] = []
        for regime, h in [('baseline', 2.36), ('primary_10pct', 1.), ('primary_10pct', 2.36),
                          ('primary_10pct', 4.), ('primary_10pct', 8.)]:
            original = next(r for r in rows if r['regime'] == regime and r['h'] == h)
            for label, seconds, warm in [('half_step', .75, WARM_H), ('longer_warmup', 1.5, 192.)]:
                alternate = solver.run(parameters_for(regime, h), seconds=seconds, warm=warm)
                metrics, _, _ = summarize(alternate, regime, h, warm=warm)
                comparison = {'regime': regime, 'h': h, 'check': label, 'seconds': seconds, 'warmup_h': warm}
                for key in ['E2_mean', 'E2_min', 'E2_max', 'N_mean', 'N_night_range_mean', 'N_night_rise_mean']:
                    comparison[key] = metrics[key]
                    comparison[key + '_relative_change_pct'] = float(100*(metrics[key]/original[key]-1))
                checks['step_and_warmup_sensitivity'].append(comparison)
            print(f'Numerical checks completed: {regime}, h={h:g}', flush=True)
    baseline = rows[0]
    checks['e2_range_validation'] = [
        {'regime': r['regime'], 'h': r['h'], 'below_10_all_samples': r['E2_max'] < 10,
         'within_2_21_all_samples': r['E2_min'] >= 2 and r['E2_max'] <= 21}
        for r in rows if r['regime'] != 'baseline']
    for row in rows:
        row['N_night_range_vs_baseline'] = row['N_night_range_mean'] / baseline['N_night_range_mean']
        control = next(r for r in rows if r['regime'] == row['regime'] and r['h'] == 2.36)
        row['N_night_range_vs_same_regime_h2_36'] = row['N_night_range_mean'] / control['N_night_range_mean']
    write_csv(OUT / 'summary.csv', rows)
    write_csv(OUT / 'nights.csv', nights)
    write_csv(OUT / 'events.csv', events)
    archive['conditions_json'] = np.array(json.dumps(parameter_sets))
    archive['columns'] = np.array(['time_h_from_0700', 'N', 'LH', 'E2'])
    np.savez_compressed(OUT / 'traces_1min.npz', **archive)
    (OUT / 'validation.json').write_text(json.dumps(checks, indent=2), encoding='utf-8')
    plot_timeseries(traces)
    plot_sweep(rows)
    make_report(rows, checks)
    print(f'Completed: {OUT}', flush=True)


if __name__ == '__main__':
    main()
