# Meeting 12 menopause-like E2 / N test

Run date: 2026-11-10. Computational experiment, not a clinical prediction.

## Result

Lower E2 production increases mean N substantially. With the E2-to-N midpoint
fixed at 30.2 pg/mL, increasing only the E2-feedback Hill exponent pushes N
toward its upper bound of 1 and suppresses its excursions in the low-E2 regimes
tested. Larger absolute N values must not be confused with larger oscillations.

For the primary low-production condition, h=2.36 gives mean N=0.994655
and mean nightly N range=0.00140973, versus baseline
0.609184 and 0.22578.
Increasing h from 2.36 to 8 changes the mean nightly range to
4.08909e-09 (0.0003% of the low-E2 h=2.36 control).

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

| Responsive production | E2 minimum over sweep | E2 maximum over sweep | Minimum % samples <10 | % within 2-21 |
|---|---:|---:|---:|---:|
| 5% | 2.172 | 4.086 | 100.000% | 100.000% |
| 10% | 2.176 | 6.067 | 100.000% | 100.000% |
| 20% | 2.186 | 10.204 | 99.207% | 100.000% |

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

| Regime / h | E2 min-mean-max (pg/mL) | Mean N | Mean nightly N range | Mean nocturnal local N rise |
|---|---:|---:|---:|---:|
| Baseline / 2.36 | 9.971 / 25.555 / 43.447 | 0.609184 | 0.22578 | 0.126405 |
| 10% responsive / 1 | 2.185 / 3.308 / 6.067 | 0.902098 | 0.0200081 | 0.0314392 |
| 10% responsive / 1.5 | 2.179 / 3.161 / 5.824 | 0.966390 | 0.00791887 | 0.0170505 |
| 10% responsive / 2 | 2.177 / 3.115 / 5.735 | 0.988534 | 0.00297351 | 0.0077593 |
| 10% responsive / 2.36 | 2.177 / 3.103 / 5.709 | 0.994655 | 0.00140973 | 0.00418278 |
| 10% responsive / 3 | 2.177 / 3.095 / 5.693 | 0.998585 | 0.00035891 | 0.00144713 |
| 10% responsive / 3.5 | 2.177 / 3.093 / 5.691 | 0.999486 | 0.000120431 | 0.000589116 |
| 10% responsive / 4 | 2.176 / 3.092 / 5.690 | 0.999810 | 3.97725e-05 | 0.000260464 |
| 10% responsive / 5 | 2.176 / 3.091 / 5.690 | 0.999972 | 4.17266e-06 | 4.00185e-05 |
| 10% responsive / 6 | 2.176 / 3.091 / 5.690 | 0.999996 | 4.23113e-07 | 6.98007e-06 |
| 10% responsive / 8 | 2.176 / 3.091 / 5.689 | 1.000000 | 4.08909e-09 | 2.19394e-07 |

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
of 6.39e-14 pg/mL over
73 retained hours. Step halving uses
0.75 seconds; longer warmup uses 192 h with the original 1.5-second step and
the same seven-day measurement duration. Clock phase is preserved.

| Regime / h | Step halving: nightly range change | Longer warmup: nightly range change | Longer warmup: local-rise change |
|---|---:|---:|---:|
| Baseline / 2.36 | -0.056% | -4.476% | -3.245% |
| 10% responsive / 1 | -0.079% | -1.335% | -22.142% |
| 10% responsive / 2.36 | -0.136% | +0.289% | +4.687% |
| 10% responsive / 4 | -0.188% | +1.941% | -0.208% |
| 10% responsive / 8 | -0.227% | +4.080% | +4.229% |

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
