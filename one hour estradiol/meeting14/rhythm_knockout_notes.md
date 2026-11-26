# Mean-preserving forcing and feedback experiment

Run `python meeting14/rhythm_knockout.py`, or double-click `Run Rhythm Knockouts.cmd`.

`rhythm_knockout_model.py` contains the Meeting 13 sinusoidal Euler equations
with four explicit experimental switches. The original model files are unchanged.
Meeting 14's square-wave MODEL.py is not the baseline for this experiment.

## Interventions

1. Baseline: sinusoidal SCN, normal sleep.
2. Constant SCN = (35 + 277)/2 = 156; normal sleep.
3. Normal SCN; constant sleep multiplier = (16*1 + 8*1.55)/24 = 1.183333.
4. Both inputs constant at those values.
5. Condition 4 with R held at its condition-4 mean: removes LH-dependent
   desensitization/recovery while retaining direct LH stimulation of E2.
6. Condition 4 with N held at its condition-4 mean: removes E2-to-N feedback
   to both GnRH pulse period and amplitude. GnRH pulsatility remains active.
7. Condition 4 with both R and N clamped: pulse-generator control.

Clamp values are computed from all 1.5-second samples over the retained 72 h
of condition 4, excluding the final endpoint. They are fixed during both warmup
and recording of each clamp experiment. These are causal loop-opening tests;
they do not delete LH stimulation or ovarian E2 production. Setting R=1 would
also remove desensitization, but would substantially increase ovarian gain.

Preserving the arithmetic mean of each forcing input does not guarantee the
same mean hormone levels, pulse frequency, or pulse amplitude. The model is
nonlinear, and pulse frequency depends on the reciprocal of the sleep multiplier.
The summary CSV therefore reports mean E2, mean LH, and actual pulse spacing.

## Measurement and checks

- 96 h warmup, then a further hour to align the retained trace to 08:00.
- Euler step 1.5 seconds; take every 280th solver value for seven-minute sampling.
- 618 samples, matching the existing Meeting 14 comparisons. The effective DFT
  window is 72.1 h, so 24 h is represented by the nearby 24.033 h bin.
- Power is raw `abs(rfft(E2))**2`, without detrending or division by sample count.
  DC is excluded from displayed spectra. Summed power within +/-5% of each target
  period matches the existing steepness heatmaps. Raw values divided by 618 give
  the earlier `|FFT|²/N` convention; condition ratios remain identical.
- Full spectra reveal peaks outside the fixed 1, 2, 4, 8, 12, 24 h target bands.
  Loss from a narrow band alone cannot establish loss of an oscillator.
- All states are checked for finite values. A six-hour baseline simulation is
  checked for exact equality against the original Meeting 13 Python solver.
- Constant-input and clamp conditions also receive 240 h warmup and a 168 h
  recording (1,440 seven-minute samples), to check persistent peak periods.

No experimental Licinio spectrum is used to infer mechanisms here. The existing
repeated one-day digitization cannot establish between-day persistence. Removing
circadian forcing can establish forcing dependence within this model, but cannot
by itself distinguish simple waveform harmonics from modulation or entrainment.

## Outputs

- `rhythm_knockout_forcing.png`: four forcing conditions, traces and labeled band-power bars.
- `rhythm_knockout_feedback.png`: constant-input feedback tests and pulse control.
- `rhythm_knockout_power.csv`: raw band powers and percentages of baseline.
- `rhythm_knockout_summary.csv`: hormone levels, pulse periods, dominant short-period peaks.
- `rhythm_knockout_samples.csv`: seven-minute E2 traces.
- `rhythm_knockout.npz`: sampled states, full spectra, parameters, and interventions.
- `rhythm_knockout_checks.json`: clamp values and longer-window checks.

## Results

Band power as a percentage of the sinusoidal baseline (baseline = 100%):

| Period | Constant SCN | Constant sleep | Both constant |
|---|---:|---:|---:|
| 1 h | 54.41% | 1.793% | 0.03455% |
| 2 h | 55.68% | 1.921% | 0.005163% |
| 4 h | 2.750% | 19.52% | 0.0006046% |
| 8 h | 8.884% | 59.56% | 0.0008259% |
| 12 h | 60.24% | 12.22% | 0.00006802% |
| 24 h | 254.32% | 487.54% | 0.00002612% |

The predicted independent 2 h oscillation does not persist at these settings.
Both-constant input produces small E2 pulses with an actual mean GnRH pulse
interval of 1.42458 h (85.475 min). The three-day FFT's nearest dominant bin
is 1.41373 h. A small fixed-band remainder is not evidence of an independent
2 h oscillator; the full spectrum shows the residual pulse-frequency peak
and its harmonic with leakage into surrounding bins.

Removing sleep variation alone reduces 2 h band power by 98.08%, although
sinusoidal SCN and both feedback mechanisms remain active. Baseline sleep
slowing multiplies the 67.5-76.73 minute intrinsic period by 1.55, giving a
possible nighttime period range of 1.744-1.982 h. Thus the nominal 2 h band
can contain sleep-slowed primary pulses; it need not be a separate feedback
oscillator. This experiment supports that interpretation, without fully
assigning every baseline spectral component to a unique mechanism.

With both inputs constant:

| Intervention | E2 peak-to-trough over sampled window | Mean pulse interval |
|---|---:|---:|
| Feedback intact | 0.7859 pg/mL | 1.42458 h |
| R clamped | 0.1182 pg/mL | 1.42459 h |
| N clamped | 0.7910 pg/mL | 1.42459 h |
| R and N clamped | 0.1182 pg/mL | 1.42459 h |

The residual period survives either clamp and the double clamp. R dynamics
strongly amplify its E2 expression; central feedback has little effect in this
particular constant-input state. This does not rule out feedback-generated
oscillations at other parameters or operating levels.

The 4, 8, 12 and 24 h bands effectively collapse only when both periodic inputs
are removed. Removing either input alone can INCREASE 24 h power: the remaining
input still has a 24 h cycle, and their nonlinear combined response need not be
additive. These results establish dependence on periodic inputs at this baseline;
they do not prove that each peak is exclusively a simple SCN harmonic.

Arithmetic mean inputs are preserved, but the operating state changes greatly:
mean E2 falls from 25.54 to 5.97 pg/mL and mean LH rises from 1.63 to 3.67.
Consequently, the experiment cannot separate loss of periodic forcing from all
consequences of that changed hormonal operating state. A further experiment
matching mean E2/LH would address a different, complementary question.

Using the actual sampled baseline N values, instantaneous pulse periods are
1.223-1.262 h while awake and 1.898-1.936 h during sleep. These ranges are
computed directly from the model's period equation, rather than inferred only
from the FFT.

The extended checks completed successfully: after 240 h warmup, all four
constant-input/clamp conditions have the same dominant short-period FFT bin,
1.4237288 h, over 168 h of recording. The six-hour baseline reproduction check
passed with exact equality for E2, LH, N, R and phase. The clamp values were
R = 0.0245024821 and N = 0.9786191752.


Plot-only update: run `python meeting14/plot_rhythm_knockout.py` to redraw saved data.
Figures show two panels (time series and bars); numeric bar labels are raw FFT power.
Legends specify constant SCN, sleep multiplier, and applicable N/R clamp values.
Full spectra remain available in the NPZ data.
