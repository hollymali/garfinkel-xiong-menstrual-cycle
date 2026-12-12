# Meeting 17 core temperature

Run `python PLOT.py` from this folder in VS Code with NumPy and Matplotlib installed. It saves `temperature_rhythms_meeting17.png` beside the script and prints the comparison by period.

`MODEL.py` uses the Meeting 10 endocrine solver for cycling E₂. The temperature equation retains basal heat, a Hill response to current E₂, activity heat, and passive cooling. The endocrine SCN gain and sleep schedule still shape the simulated E₂ trace. The thermal Hill midpoint is 30 pg/mL, the exponent is 5, and the maximum E₂ heat input is 14% of basal heat. These are the existing Meeting 10 settings.

The nonpregnant run uses full activity and ovarian E₂. The pregnant run adds 17.7 pg/mL E₂ to the ovarian concentration in both hypothalamic feedback and thermogenesis, and scales the daily ZT12–17 activity bout to 30% of baseline.

## Comparison with Cortes, Xiong et al.

After 96 h of warmup, each condition runs for three consecutive 72 h windows. Each window contributes 864 samples at 5 min intervals. The script centers the temperature trace in each window, computes FFT power at 24, 12, 8, 6, 4.8, and 4 h, and averages power across windows before normalization.

The four bars show mean power as a percentage of each source’s nonpregnant 24 h power. The printed table gives pregnancy power as a percentage of nonpregnant power at each period. Paper values are group means for seven nulliparous and seven late-pregnant mice in the Figure 1F–G section of Table S1. [Article](https://doi.org/10.1073/pnas.2611415123)
