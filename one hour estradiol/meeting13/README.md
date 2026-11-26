# Meeting 13

- **Open Meeting 13.cmd** opens the interactive model.
- **Make Meeting 13 Plots.cmd** rebuilds the five meeting figures.

| Folder | Contents |
|---|---|
| **figures/** | Finished PNGs; GUI previews are in `figures/previews/`. |
| **code/** | Plotting scripts, explorer, and checks. |
| **data/** | Saved simulation samples and numerical tables; reports are in `data/checks/`. |
| **archive/** | Earlier analyses and FFT-window comparisons. |

`MODEL.py` remains here as the single model source. Its parameters are unchanged.

## Estradiol CSV

[Default-model estradiol samples](data/meeting13_estradiol.csv) has three columns:
`simulated_time_h`, `clock_time` (HH:MM), and `e2_pg_mL`. The 618 rows use
direct model values every seven minutes, starting at model hour 97 (08:00)
after the 96-hour warmup, matching Meeting 12's Licinio comparison. Simulation
hours retain the model's original 07:00 origin; the last sample is hour
168.98333333 (07:59), just before the end of the three-day window.

Regenerate from the project folder with NumPy installed:

```shell
python -B meeting13/code/export_estradiol_csv.py
```

## Figures

- [LH desensitization × pulse amplitude](figures/lh_amplitude_joint_heatmaps_relative.png)
- [Pulse amplitude alone](figures/n_amplitude_rhythm_heatmap.png)
- [LH desensitization alone](figures/lh_desensitization_rhythm_heatmap.png)
- [SCN minimum](figures/scn_minimum_rhythm_heatmap.png)
- [Three-day E2 comparison](figures/scn_three_day_median_absolute_gap.png)
- [One-day GnRH and LH comparison](figures/gnrh_lh_one_day_model_overlay.png)

To redraw the five meeting figures from saved data without running simulations:

```shell
python meeting13/code/make_plots.py --reuse
```

[Model equations and code instructions](code/README.md)
