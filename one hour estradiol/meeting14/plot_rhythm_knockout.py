"""Redraw the saved knockout experiment without rerunning simulations."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
COLORS = ['#2879b0', '#d17b22', '#7b4ab5', '#14947b', '#dc5573', '#6c6c6c', '#151515']


def main():
    data = np.load(HERE / 'rhythm_knockout.npz')
    options = json.loads(str(data['options']))
    parameters = json.loads(str(data['parameters']))
    scn = (parameters['scn_min'] + parameters['scn_max']) / 2
    sleep = (16 + 8 * parameters['sleep_multiplier']) / 24
    r, n = options[4]['clamp_r'], options[5]['clamp_n']
    labels = [
        'Baseline: rhythmic SCN and sleep',
        f'Constant SCN = {scn:g}; normal sleep',
        f'Normal SCN; constant sleep multiplier = {sleep:.4f}',
        f'Constant SCN = {scn:g}; constant sleep multiplier = {sleep:.4f}',
        f'Both constant; R = {r:.5f}',
        f'Both constant; N = {n:.5f}',
        f'Both constant; R = {r:.5f}, N = {n:.5f}',
    ]
    powers = data['band_power']
    for name, indices in [('forcing', range(4)), ('feedback', [3, 4, 5, 6])]:
        fig, axes = plt.subplots(2, 1, figsize=(15, 10), layout='constrained')
        for i in indices:
            axes[0].plot(data['hours_from_0800'], data['E2'][i],
                         color=COLORS[i], label=labels[i], lw=1.3)
        axes[0].set(xlabel='Hours from 08:00 (three days)', ylabel='E2 (pg/mL)')
        axes[0].legend(loc='lower left', bbox_to_anchor=(0, 1.01),
                       ncol=2, fontsize=10, frameon=False)
        for j, i in enumerate(indices):
            bars = axes[1].bar(np.arange(6)+(j-1.5)*.2, powers[i], width=.18,
                               color=COLORS[i])
            percentages = 100 * powers[i] / powers[0]
            annotations = [f'{v:.2e}\n({pct:.3g}%)'
                           for v, pct in zip(powers[i], percentages)]
            axes[1].bar_label(bars, labels=annotations,
                              padding=5, fontsize=8, rotation=60)
        axes[1].set(yscale='log', ylabel=r'Raw $|\mathrm{FFT}|^2$ in +/-5% period band',
                    xlabel='Target period (h)')
        axes[1].set_xticks(np.arange(6), labels=[1, 2, 4, 8, 12, 24])
        axes[1].set_ylim(powers[list(indices)].min()*.5, powers[list(indices)].max()*80)
        for ax in axes:
            ax.grid(axis='y', alpha=.2)
            ax.set_axisbelow(True)
        title = 'Mean-preserving forcing experiment' if name == 'forcing' else (
            f'Feedback clamps: SCN = {scn:g}; sleep multiplier = {sleep:.4f}')
        fig.suptitle(title, fontsize=18)
        fig.supxlabel('Bar labels: raw FFT power; parentheses: % of original rhythmic baseline at that period.\n'
                      '618 samples every 7 min; no detrending or normalization. '
                      'Inputs held at their means; mean E2 is not matched. '
                      'Loss from a target band can include a shift in period.', fontsize=10)
        fig.savefig(HERE / f'rhythm_knockout_{name}.png', dpi=170)
        plt.close(fig)


if __name__ == '__main__':
    main()
