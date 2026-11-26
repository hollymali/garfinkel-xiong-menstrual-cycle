# Meeting 12 — ultradian parameter sweep and FFT comparison

Run `python meeting12/parameter_sweep.py` from the `one hour estradiol` directory. The explorer opens **one window** with E2/LH time series on the left, the full E2 spectrum and four zooms on the right, and parameter controls below. Both E2 and FFT panels place the gray digitized Licinio reference behind the live model.

## Current baseline

The defaults follow the corrected newer baseline in **Ultradian Rhythm Parameters** and the existing `model.py`. `sweep_model.py` provides the same equations with editable parameters and an optional Windows speed helper. Reset restores these values:

| Parameter | Default |
|---|---:|
| Basal E2 production | 6 |
| Responsive E2 production | 210.7 |
| LH activation exponent | 5 |
| LH desensitization exponent | 5 |
| E2-to-N midpoint (pg/mL) | 30.2 |
| Central Hill exponent | 2.36 |
| Fast period coefficient (min) | 67.5 |
| Slow period coefficient (min) | 76.73 |
| Sleep period multiplier | 1.55 |
| SCN minimum / maximum | 35 / 277 |
| SCN peak clock time | 23:48 (solver phase 16.8 h from 07:00) |
| GnRH / LH / E2 half-lives (min) | 4.09 / 29 / 22.53 |

The six unit coefficients remain fixed at 1, and ovarian responsiveness has a one-hour response time. Initial E2 is 19 pg/mL, matching `model.py`. Both the Python solver and Windows helper use start-of-step forward Euler updates at 1.5 seconds.

The chat's SCN minimum 25, basal production 5, desensitization exponent 8, and E2-to-N exponent 3.5 were separate experimental variants, not simultaneous baseline changes. The baseline retains the shared central exponent of 2.36 used by `model.py`. The central slider changes both feedback and N's pulse maps. `sweep_model.py` also accepts optional `e2_feedback_exponent`, `n_amplitude_exponent`, and `n_period_exponent` overrides for the three individual Hill maps. An omitted override uses `central_hill_exponent`, preserving the original model and slider behavior.

## Interpretation and controls

- One parameter at a time resets other parameters to this baseline when a value is changed. Uncheck it to explore joint changes.
- The dotted slider marker indicates the current default. Fine scale shows a smaller exploration range; Full range allows larger changes. Lo/Hi select the visible slider limits.
- PASS/FAIL and the Failures tab evaluate the displayed three days after the 96-hour warmup.
- The Robustness tab explicitly labels the saved eight-day ranges as **historical**, with their earlier defaults. Those ranges have not been recomputed for this baseline and are not shown as current passing bands.

## Licinio and FFT calculation

`licinio.csv` contains a digitized day beginning at 08:00. It is repeated across the three-day comparison and aligned to the time-series clock, which starts at 07:00. These are repeated digitized measurements, not three independently recorded days.

The FFT follows `compare.py`: both model and reference are sampled every seven minutes over 72 hours from 08:00 and transformed directly with `rfft`, without mean subtraction or detrending. Power is `abs(coefficients)**2`, with **no division by N or N²**; zero frequency and the final FFT bin are omitted from the period plots. Views cover the full spectrum and periods near 1, 2, 4–6, and 8–12 hours. Every heatmap uses this same direct magnitude-squared convention.

## Two-parameter FFT heatmaps

```shell
python meeting12/sweep_fft_heatmaps.py --relative
```

This calculates and displays six E2 heatmaps for 1, 2, 4, 8, 12, and 24 hours, saving `fft_heatmaps_relative.png`, the numeric arrays in `fft_heatmaps.npz`, and a readable `fft_heatmaps.csv`, all beside the scripts. Omit `--relative` for raw-power panels saved as `fft_heatmaps.png`. Add `--no-show` to save without opening a window. Requires NumPy and Matplotlib.

Both steepness ranges are 1–5: X sweeps LH desensitization (`inhibition_exponent`, steps of 0.5); Y sweeps **only** E2-to-N feedback (`e2_feedback_exponent`, steps of 0.25). All other parameters stay at `REFERENCE`, including the N-to-pulse exponents at 2.36. Edit `LH_STEEPNESS` and `E2_N_STEEPNESS` near the top of the sweep script to change the grid. The solver uses its existing 1.5-second step and 96-hour warmup. The optional Windows helper uses the same independent feedback exponent as the Python solver.

Every cell supplies all six powers from the same simulated E2 trace. The seven-minute grid has 618 samples: its nearest frequency bins correspond to approximately 1.0014, 2.0028, 4.0056, 8.0111, 12.0167, and 24.0333 hours. Each raw-power panel has its own labeled color scale starting at zero. These are single-bin powers, not integrated bands or tracking a shifting peak. No period is assumed to stay unchanged; the script prints each power's measured minimum, maximum, and baseline value.

To redraw saved data without repeating the simulations:

```shell
python meeting12/plot_fft_heatmaps.py
```

For a visual comparison of stability, run `python meeting12/plot_fft_heatmaps.py --relative`. This saves `fft_heatmaps_relative.png`, dividing each displayed power by that period's own baseline power. All six panels share one logarithmic color scale: white is 100% of baseline, blue is weaker, and red is stronger. The bottom colorbar tip includes all values below 12.5% of baseline; a top tip appears if values exceed 800%. This display ratio leaves the saved raw FFT powers (`|rFFT|²`, no `/N`) unchanged. The original raw-power view uses separate scales, so colors cannot be compared directly between its panels.

## Verification

```shell
python -B meeting12/check_parameter_sweep_fft.py
```

This checks agreement with `model.py`, Python/Windows solver parity, the direct magnitude-squared FFT convention without mean subtraction or sample-count normalization, single-window rendering, clock alignment, slider updates, reset, tabs, endpoint controls, and plot limits. It saves the combined preview to `parameter_sweep.png`. NumPy and Matplotlib are required.
