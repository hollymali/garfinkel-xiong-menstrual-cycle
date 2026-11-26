# Earlier FFT and sensitivity results

These files are preserved historical analyses, moved out of the active meeting folder during consolidation.

- `fft_heatmaps.npz`, `.csv`, `.png` and `_relative.png`: LH desensitization versus **E2→N feedback only**, with the N→pulse period and amplitude exponents fixed at 2.36. These are different axes from the current LH-versus-amplitude figure.
- `window_2p5min`, `window_5min`, `window_15min`: earlier fixed-minute FFT-band comparisons. The current figures use ±5% of each target period instead.
- `window_comparison.csv`: comparison of those earlier bands.
- `local_sensitivity.csv`, `sensitivity_across_grid.csv`, `sensitivity_summary.csv`, `variation_steepness_1p5_to_4.csv`: sensitivity results from the feedback-only experiment.

The saved data keep their original baseline, sampling windows, and FFT bands. All archived heatmap powers and PNGs have been refreshed using direct `|rFFT(E2)|²`, without mean subtraction or division by N or N². Finite-period powers and baseline ratios agree with the earlier calculation within floating-point roundoff. The regression results are recorded in `../../data/checks/power_calculation_verification.json`.

From the project folder, redraw the archived ±5% figure with:

```shell
python meeting13/code/plot_fft_heatmaps.py --data meeting13/archive/feedback_fft/fft_heatmaps.npz --relative --no-show
```
