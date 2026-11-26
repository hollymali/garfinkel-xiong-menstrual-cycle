# Pregnancy E2 experiment: interpretation and sources

Run `python meeting14/pregnancy_e2_sweep.py` or `Pregnancy E2 Sweep.cmd`.
The simple script generates three figures and CSV/NPZ data beside itself.

## Observed human E2

Schock et al. (2016), Table 3, reports the following total serum estradiol
concentrations in 50 women. Values were converted from ng/mL to pg/mL by
multiplying by 1,000. The intervals describe the study population, not
clinical reference limits.

| Sampling weeks | Median (pg/mL) | 10th-90th percentiles (pg/mL) |
| --- | ---: | ---: |
| 10-12 | 2,180 | 1,160-3,590 |
| 20-22 | 9,710 | 5,330-15,100 |
| 35-37 | 20,400 | 12,800-32,900 |

Source: [Hormone concentrations throughout uncomplicated pregnancies: a longitudinal study](https://doi.org/10.1186/s12884-016-0937-5).

These are total circulating concentrations, not isolated placental E2.
The simulations retain the follicular ovarian equation and impose an
additional constant source. Inputs of 2,000, 10,000 and 20,000 pg/mL explore
roughly comparable concentration scales, without assigning trimester labels
or claiming that early pregnancy E2 is exclusively placental.

## Connection to Ivy's paper

Cortes, Xiong et al. (2026) measured mouse core temperature and identified
pregnancy-associated damping of circadian and ultradian rhythms. Their
experiments implicate estrogen receptor alpha signaling in the preoptic
area; Figure 1 includes 24-, 12-, 8-, 6-, and 4.8-hour temperature components.

Source: [Pregnancy damps thermoregulatory rhythms across timescales through neural estrogen signaling in mice](https://doi.org/10.1073/pnas.2611415123).

Our experiment tests a different, potentially complementary hypothesis:
sustained E2 suppresses N, reducing GnRH/LH drive and ovarian E2 fluctuations.
It has no temperature variable or preoptic estrogen-signaling equation.
Thus, E2 rhythm damping is a qualitative parallel, not a reproduction of
the paper's mechanism or a prediction of mouse temperature FFT power.
Human serum concentrations cannot be assigned directly to mouse pregnancy.

## Figures and numerical methods

- `pregnancy_e2_human_levels.png`: observed human medians and percentiles.
- `pregnancy_e2_traces_spectra.png`: separate fixed-input runs, with the
  original model and repeated digitized Licinio reference. Time traces
  have their own means subtracted ONLY for display, keeping equal y-axis
  limits so increased background E2 does not conceal fluctuations. Their
  mean total E2 values appear in the panel titles. FFT inputs remain raw.
  Power panels use grouped bars at 1, 2, 4, 4.8, 6, 8, 12, and 24 hours,
  summing the same +/-5% period bands as the heatmap, with a shared
  logarithmic y-axis. Downward markers indicate power at or below the
  1e-6 display limit; raw values are preserved in the data files.
  Each bar is labeled with its power to two significant figures in
  scientific notation. Values at or below the display limit are labeled `≤1e-6`.
- `pregnancy_e2_rhythm_heatmap.png`: power ratios to the original model
  and absolute E2 peak-to-trough size across the input sweep. Columns are
  separate concentration experiments, not gestational time points.

All simulations use the original sinusoidal SCN and sleep modulation,
96-hour warmup, 1.5-second forward Euler steps, and an analysis window
starting at 08:00 (97 elapsed hours, reported hour 104). Each FFT has 618 samples every seven
minutes. Power is raw squared rFFT magnitude, without detrending or
normalization. DC and Nyquist are omitted from displayed spectra. Bands
sum bins within +/-5% of each target period (1, 2, 4, 4.8, 6, 8, 12, 24 h).
This preserves existing project conventions; it is not asserted to be
identical preprocessing to the mouse temperature study.

The heatmap display floors ratios at 1e-6; raw values are retained in
`pregnancy_e2_sweep_summary.csv` and `pregnancy_e2_sweep.npz`. Extremely small
values at high inputs should be read as effectively absent model rhythms,
not meaningful differences in biological rhythm strength.

The experiments cannot establish gradual damping across pregnancy: all
parameters, binding assumptions, and clearance remain those of the
follicular model. They do not simulate hCG, progesterone, pregnancy-related
adaptation, or the changing ovarian/placental contribution across gestation.

## Results from this sweep

| Added E2 (pg/mL) | E2 peak-to-trough (pg/mL) | 24 h power / original |
| ---: | ---: | ---: |
| 0 | 33.23 | 1.00 |
| 20 | 44.16 | 2.32 |
| 30 | 34.92 | 1.51 |
| 40 | 11.25 | 0.301 |
| 50 | 1.83 | 0.00378 |
| 60 | 0.0504 | 0.00000249 |
| 100 | 0.000000219 | effectively absent |
| 2,000-20,000 | unresolved at numerical precision | effectively absent |

Suppression is not monotonic at low inputs: some rhythms initially
strengthen. The model becomes effectively flat well below the human
pregnancy concentration scale. This does not establish the timing of
rhythm damping across gestation or demonstrate temperature damping.

Validation: the zero-input and 100 pg/mL traces matched the prior original
and experimental comparisons exactly, all saved states and power ratios
were finite, and total E2 equaled ovarian E2 plus the maintained input.
