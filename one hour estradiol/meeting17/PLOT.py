"""Compare Meeting 17 with Cortes, Xiong et al., PNAS Figure 1F–G."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from matplotlib.ticker import NullLocator

from MODEL import OUTPUT_H, PREGNANT_ACTIVITY_MULTIPLIER, PREGNANT_ADDED_E2, run

PERIODS_H = np.array([24, 12, 8, 6, 4.8, 4])
SAMPLE_INTERVAL_H = 5 / 60

# Group means calculated from seven mice per group in SI Appendix Table S1
# (Figure 1F,G section), DOI 10.1073/pnas.2611415123.
PAPER_CYCLING_POWER = np.array([184.79987, 21.34881, 45.89653, 11.45554, 10.91041, 2.80720])
PAPER_PREGNANT_POWER = np.array([5.22341, 3.10351, 4.45437, 0.49441, 0.81730, 0.61757])
WINDOW_COUNT = 3


def harmonic_power(time_h, temperature):
    """Return power at the six exact harmonic bins in a 72-hour window."""
    sample_hours = np.arange(round(OUTPUT_H / SAMPLE_INTERVAL_H)) * SAMPLE_INTERVAL_H
    samples = np.interp(sample_hours, time_h, temperature)
    coefficients = np.fft.rfft(samples - samples.mean())
    harmonic_bins = np.rint(OUTPUT_H / PERIODS_H).astype(int)
    return np.abs(coefficients[harmonic_bins]) ** 2 / samples.size


def mean_power(time_h, temperature):
    """Average three 72-hour spectra, weighting each window equally."""
    powers = []
    for window in range(WINDOW_COUNT):
        start = window * OUTPUT_H
        retained = (time_h >= start) & (time_h <= start + OUTPUT_H)
        powers.append(harmonic_power(time_h[retained] - start, temperature[retained]))
    return np.mean(powers, axis=0)


def plot_comparison(cycling_power, pregnant_power):
    groups = [
        100 * PAPER_CYCLING_POWER / PAPER_CYCLING_POWER[0],
        100 * PAPER_PREGNANT_POWER / PAPER_CYCLING_POWER[0],
        100 * cycling_power / cycling_power[0],
        100 * pregnant_power / cycling_power[0],
    ]
    names = [
        'Ivy · nonpregnant', 'Ivy · late pregnancy', 'Model · nonpregnant',
        f'Model · late pregnancy (+{PREGNANT_ADDED_E2:g} pg/mL E₂, '
        f'{PREGNANT_ACTIVITY_MULTIPLIER:.0%} activity)',
    ]
    colors = ['#087974', '#74c7b5', '#6a409d', '#df87af']
    fig, ax = plt.subplots(figsize=(12.8, 6.25))
    fig.subplots_adjust(left=.093, right=.987, bottom=.17, top=.76)
    fig.text(.093, .922, 'Core temperature rhythms before and during pregnancy',
             fontsize=21, weight='bold', color='#192940')
    fig.text(.093, .864, 'Each source is scaled to its own nonpregnant 24 h power (100%).',
             fontsize=12, color='#415571')
    x = np.arange(len(PERIODS_H))
    for values, offset, color, name in zip(groups, [-.30, -.143, .105, .262], colors, names):
        ax.bar(x + offset, values, .146, color=color, label=name)
        for position, value in zip(x + offset, values):
            label = f'{value:.2f}' if value < 1 else f'{value:.1f}'.removesuffix('.0')
            ax.annotate(label, (position, value), xytext=(0, 4), textcoords='offset points',
                        ha='center', fontsize=8.5, color='#192940')

    ax.set_yscale('log')
    ax.set_ylim(.08, 185)
    ax.set_yticks([.1, 1, 10, 100], labels=['0.1%', '1%', '10%', '100%'])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xticks(x, [f'{h:g} h' for h in PERIODS_H])
    ax.set_ylabel('Relative spectral power (log scale)', labelpad=12)
    ax.tick_params(length=0, pad=7, labelcolor='#223650')
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='#d8e2ed', linewidth=.8)
    ax.spines[['top', 'right', 'left']].set_visible(False)
    ax.spines['bottom'].set_color('#cbd8e6')
    fig.legend(*ax.get_legend_handles_labels(), loc='lower left', bbox_to_anchor=(.088, .768),
               ncol=4, frameon=False, fontsize=10, handlelength=1.0, columnspacing=1.4)
    fig.text(.093, .066, 'Mouse data: Cortes, Xiong et al., Fig. 1F–G and Table S1 '
             '(7 mice per group).   Model: mean power across three 72 h windows.',
             fontsize=9.5, color='#415571')
    output = Path(__file__).with_name('temperature_rhythms_meeting17.png')
    fig.savefig(output, dpi=180, facecolor='white')
    plt.close(fig)
    return output


if __name__ == '__main__':
    trajectory = run(output_h=WINDOW_COUNT * OUTPUT_H)
    cycling_power = mean_power(trajectory['hour'], trajectory['cycling_temperature_c'])
    pregnant_power = mean_power(trajectory['hour'], trajectory['pregnant_temperature_c'])
    output = plot_comparison(cycling_power, pregnant_power)
    print('Period     Model retained    Paper retained')
    for i, period in enumerate(PERIODS_H):
        print(f'{period:5g} h {100 * pregnant_power[i] / cycling_power[i]:15.2f}%'
              f'{100 * PAPER_PREGNANT_POWER[i] / PAPER_CYCLING_POWER[i]:17.2f}%')
    print(f'Saved {output.name}')
