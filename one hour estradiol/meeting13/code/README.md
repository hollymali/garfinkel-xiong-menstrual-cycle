# Meeting 13: three independent central exponents

Open **../Open Meeting 13.cmd** on Windows, or run `python "meeting13/code/parameter_sweep.py"` from the project directory with NumPy and Matplotlib installed.

The explorer opens on **Steepness** with these independent controls:

| Control | Parameter | Default | Full exploration range |
|---|---|---:|---:|
| E2 → N feedback | `e2_feedback_exponent` | 2.36 | 1–5 |
| N → GnRH pulse period | `n_period_exponent` | 2.36 | 1–5 |
| N → GnRH pulse amplitude | `n_amplitude_exponent` | 2.36 | 1–5 |

E2 feedback determines both initial N and the E2-inhibited N target. The period exponent appears only in the N Hill map used for pulse timing. The amplitude exponent appears only in the N Hill map used for the GnRH pulse jump. The feedback system can propagate each change to other states over time.

The old shared `central_hill_exponent` is absent from the new model interface. In the GUI, **One parameter at a time** resets other controls to their defaults when you change a value. Uncheck it to retain multiple independent changes. Reset restores all three exponents to 2.36. **Scale: fine around target** narrows the visible range; full range is 1–5 for each new exponent.

All other parameters, initial E2 of 19 pg/mL, one-hour ovarian response, 1.5-second forward Euler updates, 96-hour warmup, E2/LH plots, and digitized Licinio overlay follow the latest Meeting 12 explorer. Both Python and the optional Windows accelerated solver use the separate parameters. The live explorer samples model and Licinio E2 every seven minutes and calculates `|rFFT(E2)|²` directly, without subtracting the mean or dividing by N or N².

## Baseline comparison

The latest `meeting12/model.py` uses a shared exponent of **2.36**. The live Meeting 12 explorer imports `meeting12/sweep_model.py`, which uses the same default and already supports optional separate overrides. Meeting 13 was built from that editable solver and the latest `meeting12/parameter_sweep.py`.

All three Meeting 13 defaults are **2.36**, reproducing Meeting 12's original shared-exponent baseline while retaining independent controls. Other model parameters are unchanged.

## GnRH pulse period and sleep

With time $t$ in hours from 07:00, define clock hour $h(t)=(t+7)\bmod 24$. The GnRH pulse period (minutes) uses a single sleep multiplier:

$$
P(N,t)=\left[P_{\max}-(P_{\max}-P_{\min})\frac{N^{h_P}}{1+N^{h_P}}\right]M_{\mathrm{sleep}}(t).
$$

The existing Meeting 13 default is preserved:

$$
M_{\mathrm{sleep}}(t)=
\begin{cases}
1.55, & 23\le h(t)<24\;\text{or}\;0\le h(t)<7,\\
1, & 7\le h(t)<23.
\end{cases}
$$

The sleep case uses the existing adjustable `sleep_multiplier` parameter, whose default remains **1.55** so the simulations stay identical. Set `sleep_multiplier=1.57` to use **1.57** in the sleep case instead. Both the Python and Windows solvers apply this direct piecewise multiplier. The returned `sleep_indicator` array remains available for the existing sleep-shading plot; pulse timing no longer uses the expanded indicator expression.

## Historical results

The Robustness tab retains the old eight-day shared-exponent ranges only as historical results, with their earlier parameter defaults. It labels the old central exponent **Shared central exponent (historical)**. The three new sliders have no passing bands or independently validated robustness ranges. Their 1–5 ranges are exploration limits. PASS/FAIL still measures only the displayed three days against the existing criteria.

The plotting code formerly saved in a separate `Meeting 13` folder has been recovered into this `meeting13` folder and now uses `../MODEL.py`. The five current meeting figures are rebuilt by `make_plots.py`; see [the figure index](../README.md). Earlier feedback-only results and FFT-window comparisons retain their original parameter provenance in `../archive/feedback_fft`; they are distinct historical analyses.

## Files and verification

- `MODEL.py`: parameterized Python model and Windows solver source, with one 23-parameter argument order.
- `parameter_sweep.py`: live GUI with the three sliders, matching equation labels, and historical range labeling.
- `../data/licinio.csv`: exact copy of Meeting 12's digitized reference so the explorer runs independently.
- `check_meeting13.py`: repeatable numerical and headless GUI checks.
- `../data/checks/setup_manifest.json`: original setup source hashes plus the current Meeting 12 snapshot recorded after the authorized power-calculation refresh.
- `../data/checks/verification.json`: results of the completed checks.
- `../figures/previews/parameter_sweep.png` and `../figures/previews/historical_ranges_preview.png`: rendered GUI previews.

Run `python -B "meeting13/code/check_meeting13.py"` to repeat the checks. It compares every state over the full 169-hour integration with the old shared-2.36 solver; reproduces the current fixed shared-2.36 model; checks each mathematical map and Windows argument handling at independent and mixed settings; forces the Python fallback; and exercises slider/FFT updates, joint edits, bounds, reset, all tabs, and historical labels. It checks the Meeting 12 file hashes before and after.

Current verification results are saved in `../data/checks/verification.json`. The 2.36 / 2.36 / 2.36 defaults exactly reproduce the original 169-hour shared-2.36 integration; the GUI, Reset, Windows/Python parity, and displayed three-day target checks pass. Software checks and the existing three-day biological target are reported separately; the historical shared-exponent bands are not independent validation.

The project's `create_meeting13.py` reconstructs the setup because the original chat attachment was unavailable. It reads Meeting 12 without changing it, creates the organized model, explorer, shared paths, data and provenance manifest, and refuses to replace any different existing file. Re-running it with unchanged inputs verifies the same files. Use `--source` and `--output` to generate a separate copy.

## Plotting

Run `python meeting13/code/make_plots.py` from the project folder, or use the meeting folder's **Make Meeting 13 Plots.cmd**. Add `--reuse` to redraw saved data without new simulations. Finished PNGs go to `../figures/`; saved samples and tables go to `../data/`; verification reports go to `../data/checks/`.

The five meeting figures use 618 raw E2 samples every seven minutes after 96 h warmup. Joint and amplitude-only figures start at 08:00; LH-only and SCN figures start at 07:00. FFT bands span ±5% of each target period (1, 2, 4, 8, 12 and 24 h), containing 7, 3, 1, 1, 1 and 1 bins. Every heatmap sums direct `|rFFT(E2)|²`, with no mean subtraction, division by N or N², smoothing or interpolation. Circadian shares are ratios of raw nonzero-frequency powers with the proper one-sided weights; they need no sample-count normalization. Sine-fit gaps are median and mean absolute residuals, rather than MAD around E2's median.

Additional scripts preserve distinct experiments:

- `plot_gnrh_lh_one_day.py`: direct GnRH/LH traces and peak-delay audit.
- `pulse_steepness_heatmaps.py`: independent amplitude-versus-period sweeps; `--fine` narrows the range.
- `sweep_central_hill_heatmaps.py`: all three central exponents change together.
- `steepness_one_at_a_time_heatmaps.py`: LH, E2-feedback-only or shared-exponent sweeps.
- `analyze_scn_rhythms.py`: SCN harmonic-power and joint-sine-fit comparison.
- `sweep_fft_heatmaps.py`: LH-versus-E2-feedback sweep.
- `plot_fft_heatmaps.py --data PATH.npz --relative --no-show`: shared joint-heatmap renderer.

Each script runs from `meeting13/code/` and writes into the organized output folders.
