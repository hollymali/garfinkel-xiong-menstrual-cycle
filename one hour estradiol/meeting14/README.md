# Meeting 14 experiments

Reported hour zero is midnight. Integration begins at 07:00 with the
original initial hormone levels and pulse phase. Sleep spans 23:00–07:00.
The sinusoidal SCN peaks at 23:48 (`scn_phase = 23.8`), and the default
square-wave SCN is high from 20:00 to 08:00.
Licinio's digitized trace starts at 08:00, so the aligned model window
starts at reported hour 104, after 97 hours of integration. The two
analyses with 07:00 windows start at reported hour 103, after 96 hours of
integration. The coordinate shift preserves the integration grid, sample
indices, and FFT powers.

## One unrepeated day: Licinio versus the default model

Run `python meeting14/compare_one_day_licinio.py` to save
`one_day_licinio_power.png`, plus samples, full FFT bins, and +/-5% band
powers as `one_day_licinio_*.csv`. The figure shows the sampled E2 traces,
spectrum, and 1 h, 2 h, 4-6 h, and 8-12 h zooms.

Uses all 206 original digitized samples from `meeting13/data/licinio.csv`
directly, without repetition or interpolation. The default sinusoidal model
uses the original solver in `meeting13/MODEL.py`. It samples from 08:00,
retaining every 280th solver value (7 minutes). Both series have the same
clock times and sample count.

The first-to-last sample span is 23 h 55 min; FFT duration N times dt is
24 h 2 min because 24 hours is not divisible by 7 minutes. Frequency spacing
is about 0.04161 cycles/h. The nominal 1, 2, 4, 8, and 12 h bins occur near
1.0014, 2.0028, 4.0056, 8.0111, and 12.0167 h. No zero padding is used.
Dots mark the actual bins; connecting lines do not add frequency resolution.

Power remains raw `abs(rfft(E2))**2`, without detrending, mean subtraction,
tapering, or normalization. DC, Nyquist, and the approximately 24 h bin
are omitted from the figure; the full FFT CSV retains them for transparency.
A one-day FFT does contain a daily bin, but one cycle cannot establish a
recurring daily rhythm. Even the 12 h bin covers only about two cycles.
The finite window can still produce spectral leakage without repeating data.
Raw FFT squared depends on sample count, so compare model versus Licinio
within this figure; do not compare its absolute heights directly with the
three-day plots. For exact repetition three times, matching-bin raw powers
would scale by nine; the older periodic interpolation is not exact tiling.

## High-resolution steepness heatmaps

Run `python meeting14/steepness_individual_heatmaps.py` for the two individual
heatmaps. Add `--reuse` to redraw from the saved samples.
The [joint sweep](../meeting15/steepness_2d_heatmaps.py) now lives in
Meeting 15. It redraws from the saved power grid by default. Add
`--simulate` to compute it again with NumPy.
`Make Steepness Heatmaps.cmd` runs the individual sweeps and redraws the
joint figures.

- `steepness_individual_heatmaps.py`: varies LH desensitization alone, then
  N-to-GnRH **pulse amplitude** alone. Saves `lh_desensitization_rhythm_heatmap.png`
  and `n_amplitude_rhythm_heatmap.png`.
- `meeting15/steepness_2d_heatmaps.py` varies those same two parameters
  together. It saves `lh_amplitude_joint_heatmaps_relative.png` and
  `lh_amplitude_joint_heatmaps_raw.png` in Meeting 15, each with six panels.
- `rhythm_power.py`: holds the shared grid and model import, plus the
  individual sweep's FFT and export functions. Edit `STEP` here to change
  grid resolution.

Both axes span **1-5 in 0.05 steps**, with the exact N-amplitude default 2.36
also included: 81 LH settings, 82 amplitude settings, and **6,642 joint
simulations**. The old individual grids used 0.2 or 0.25 increments and the
joint grid used 0.25. All PNGs use one colored cell per simulation and are
saved at **300 dpi**. CSVs and NPZs retain absolute power and ratios to the
default. NPZ power arrays put the six rhythm bands on the **last** axis.

These scripts use the original sinusoidal solver and its elapsed-time grid. Only
`inhibition_exponent` and/or `n_amplitude_exponent` vary. E2-to-N feedback
and N-to-pulse-period exponents stay at 2.36; LH activation stays at 5.

The individual sweeps start their three-day FFT window at **08:00** after
97 hours of integration. They use 618 samples every 280 solver steps
(7 minutes) and sum raw `abs(rfft(E2))**2` within +/-5% of each target
period and retain the 618 samples per cell in their NPZs. Their relative
plots use the 0.5-3x blue/white/red scale.

The joint sweep uses **one 42-day FFT** per setting. It starts at 08:00
after the same 97 hours of integration, with a 1.5-second Euler
timestep and seven-minute sampling. Shifting the old three-day record by
three days changed 4 h power by a median factor of 2.9 across 24 settings in
the patchy region. Halving the solver timestep changed it by about 0.4%.
Shifting the 42-day record by 7 or 21 days changed its 4 h power by about
7% or 10%, respectively, in that subset.

The script sums `2 * abs(rfft(E2))**2 / sample_count**2` within +/-5% of
**1, 2, 4, 8, 12, and 24 h**, giving one-sided band power in `(pg/mL)^2`.
The relative plot divides by the default cell's
power under the same method and uses a 0.125-8x log scale. The absolute plot
has a separate linear color scale per rhythm. The absolute powers use
different units from the raw squared FFT values in the individual sweeps.
The joint NPZ stores the band powers and analysis settings. `--reuse` redraws
the current archive, and older archives require a fresh simulation.

The sweeps use Node.js when available to batch the Euler updates, with
the original Meeting 13 solver as a fallback. The joint sweep runs
up to eight jobs concurrently.
These sweeps do not check the model's PASS criteria.

## Square-wave SCN experiment

Run `python meeting14/square_scn_heatmap.py` from the project directory
(requires NumPy and Matplotlib), or double-click `Make Meeting 14 Plot.cmd`.

- `MODEL.py`: plain Python copy of the Meeting 13 Euler equations; the
  SCN waveform and phase change. The optional compiled solver is omitted.
- `square_scn_heatmap.py`: runs the 21 simulations and saves the heatmap,
  raw FFT data (`.npz`), and band-power table (`.csv`) beside the script.

SCN is **277 from 20:00 to 08:00**, and **scn_min from 08:00 to 20:00**.
The high plateau is solver hours **[20, 32)**, repeated every 24 hours.
`scn_phase = 2` specifies its center at 02:00.
This preserves the old period, extrema, and daily mean for each minimum,
while changing the waveform and its phase. This nighttime-high default
replaces the earlier daytime-high experiment. It had lower mean absolute
error against Licinio in the two-timing comparison; it is not an optimized
best fit across all possible phases.
The sleep multiplier remains separate, at the current Meeting 13 default
of 1.55 during 23:00–07:00.

The sweep uses SCN minima 25–45 in steps of 1; apart from SCN phase, all
other parameters match the local Meeting 13 model. The integration step is 1.5 seconds. After
the 96-hour warmup the model reaches 07:00 (reported hour 103).
The 72-hour window retains every 280th E2 value, for 618 samples
spaced 7 minutes apart.

As in the current Meeting 13 SCN heatmap, power is raw `abs(rfft(E2))**2`,
without detrending, mean subtraction, or division by sample count. Sum
bins within ±5% of periods 1, 2, 4, 8, 12, and 24 hours. The heatmap shows
each band's square-wave power divided by its **original sinusoidal SCN**
baseline power at SCN min 35, max 277, with the original peak at 23:48.
The baseline uses the local sinusoidal solver with identical sampling.
Thus the square-wave column at minimum 35 is not necessarily 1x. Blue/white/red and the 0.5–3x scale
match Meeting 13. The lower panel shows 24-hour band power as a percentage
of all oscillatory power (DC excluded; Nyquist half weighted).

This is a waveform experiment; the plot does not assess the model's PASS criteria.

## Constant mean SCN versus original default SCN

Run `python meeting14/compare_scn_removed.py` to generate
`scn_removed_comparison.png`, a grouped bar graph for the 1, 2, 4, 8, 12,
and 24-hour bands. Each group compares constant SCN = 156, default SCN, and
digitized Licinio. The y-axis shows raw squared FFT magnitude on a
logarithmic scale so weak and strong rhythms remain visible.

The intact condition uses the local cosine SCN with minimum 35, maximum
277, and a peak at 23:48. The constant condition sets both
SCN bounds to (35 + 277) / 2 = 156. This removes SCN's daily oscillation
while preserving its mean multiplier. All other parameters, including
sleep modulation, remain unchanged. Because the model is nonlinear,
mean GnRH/LH and E2 need not stay the same.

This replaces the earlier SCN = 1 experiment. Existing script and output
filenames (`compare_scn_removed.py`, `scn_removed_*`) are retained; the
figure labels and CSV columns now identify the constant-156 condition.

Sampling and band summation follow the Meeting 13/14 SCN heatmap: 96-hour
warmup followed by 72 hours starting at 07:00 (reported hour 103), every
280th solver value (7 minutes),
618 samples, no detrending or normalization, and summed power within
5% of each target period. Licinio is loaded from `meeting13/data/licinio.csv`,
with the digitized day repeated by periodic linear interpolation. Its
08:00 time origin is shifted by one hour to align with the model window
starting at 07:00. All three traces use the same sample count and FFT bands.
The full spectrum and band powers for all three conditions are also saved
as CSV files, with samples and FFT powers in `scn_removed_power.npz`.

## Constant-SCN time series and Licinio spectrum

Run `python meeting14/compare_constant_scn_licinio.py` to generate
`constant_scn_licinio_comparison.png`. It compares constant SCN = 156
(orange), the default sinusoidal SCN model (blue), and the repeated
digitized Licinio day (gray) in every panel, with an E2 time series,
full spectrum, and the explorer's 1 h, 2 h, 4-6 h, and 8-12 h zooms.
Sleep modulation stays active and all other parameters remain at default.

The FFT uses the explorer's clock window of three days from **08:00**
(reported hour 104), with 618 samples every 280 solver steps, raw squared FFT magnitude,
no detrending or normalization, and DC/Nyquist omitted from the plots.
Unlike the bar graph's 07:00 window, this window exactly matches the
explorer's FFT timing. Spectra show individual bins rather than summed
period bands. The time series displays one-minute model points and the
original digitized Licinio points repeated daily. CSV/NPZ files beside
the figure retain the seven-minute samples and powers for all three traces.

## Square-wave time series and Licinio spectrum

Run `python meeting14/compare_square_scn_licinio.py`, or double-click
`Compare Square SCN Licinio.cmd`. The figure is
`square_scn_licinio_comparison.png`; samples and spectra are saved as CSV
and NPZ files alongside it. Change `SCN_MIN` in the script to try another
minimum (default 35; maximum 277).

The figure overlays square-wave model E2 in red, the original sinusoidal
default in blue, and the gray digitized Licinio day repeated three times.
The local sinusoidal solver uses minimum 35, maximum 277, and its
original 23:48 peak. The figure shows both
models' LH in a separate panel with the same clock times and sleep shading,
both SCN waveforms, and then shows
the same full spectrum and four zoom windows as the Meeting 13 visualization
tool. These are absolute raw squared FFT magnitudes, not the heatmap's
ratios to the sinusoidal baseline. Every FFT panel includes both models
and Licinio. CSV/NPZ outputs also include sinusoidal E2, LH, and FFT power.

To match that tool's clock window, the FFT starts at **08:00**, reported hour 104,
and uses 618 raw model samples every 280 solver steps (7 minutes).
The gray Licinio FFT uses the same periodic interpolation of the digitized day as
the tool. No detrending, mean subtraction, or sample-count normalization
is used; DC and the final Nyquist bin are omitted from the spectrum plots.
The E2 and LH model curves are displayed at one-minute intervals.
LH is also included in the saved seven-minute samples (CSV and NPZ).

## Compare daytime-high and nighttime-high square SCN

Run `python meeting14/compare_square_scn_timing.py` to generate
`square_scn_timing_comparison.png`. The timing comparison uses
`scn_phase = 14` for a high plateau from 08:00 to 20:00 and `scn_phase = 2`
for a high plateau from 20:00 to 08:00. The main square-wave model uses
the nighttime-high default.
Both E2 traces are compared against the same repeated Licinio day, with
aligned LH and SCN panels. The figure reports mean absolute error in pg/mL
over the same 618 seven-minute samples starting at reported hour 104.
There is no fitted time shift or amplitude adjustment. CSV and NPZ files
save the samples, mean absolute errors, and root mean square errors.

## Experimental placental E2 input

Run `python meeting14/compare_placental_e2.py`, or double-click
`Compare Placental E2.cmd`. Change `PLACENTAL_E2 = 100.0` in the comparison
script to adjust the maintained placental concentration (pg/mL). This is
an exploratory value, not a calibrated pregnancy concentration.

`placental_e2_model.py` is a plain Python copy of the local
sinusoidal solver. It retains the ovarian E2 equation and defines
`Etotal = E2 + placental_e2`. Both initial N and its differential equation
use Etotal. The placental contribution is independent of LH and R and is
present throughout warmup and output; it is a maintained concentration,
not a production rate. Zero placental input recovers the local sinusoidal baseline.

`placental_e2_comparison.png` overlays experimental total E2, the original
sinusoidal model, and the repeated digitized Licinio day, with three-day
time series, full FFT spectrum, and four period zooms. FFTs use 618 samples
every seven minutes from 08:00 after warmup, raw squared FFT magnitude,
no detrending or normalization, and omit DC and Nyquist in the plot.
CSV/NPZ outputs include total E2, ovarian E2, placental E2, N, and spectra.
A constant E2 offset contributes only to DC directly; changes in nonzero
FFT power arise from its effect on the model's feedback dynamics.

This isolates an additional E2 source. It does not model the other
endocrine changes of pregnancy or recalibrate the follicular parameters.

## Pregnancy E2 concentration sweep

Run `python meeting14/pregnancy_e2_sweep.py` or `Pregnancy E2 Sweep.cmd`.
See `pregnancy_e2_notes.md` for sources, interpretation, and figure details.
The three figures show observed human pregnancy E2, model time traces and
spectra, and power ratios across independent added-E2 concentrations.
Human serum values are total E2, not isolated placental production. The
model remains a follicular endocrine model, without a temperature output;
this is a concentration experiment, not a gestational trajectory.

## Mean-preserving forcing and feedback experiment

Run `python meeting14/rhythm_knockout.py` or `Run Rhythm Knockouts.cmd`.
Four conditions independently remove SCN and sleep rhythms while retaining
arithmetic mean inputs. Under both constant inputs, additional experiments
clamp R, N, or both at their condition-4 means. See `rhythm_knockout_notes.md`
for intervention definitions, FFT conventions, results, and interpretation.
