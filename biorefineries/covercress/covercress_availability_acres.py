#!/usr/bin/env python3
"""CoverCress acreage availability: current commercial vs future trials (not commercialized)."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator

# Same palette as band_plot.BAND_PALETTE for 6k / 10k / 15k acres
CABBI_COLORS = {
    'blue_light': '#b2e0e5',
    'blue': '#82cfd0',
    'teal': '#00a996',
    'teal_green': '#1a8476',
    'green_soft': '#3ba459',
    'green_dirty': '#8ead3e',
    'green': '#007f3d',
    'yellow': '#ffdd50',
    'orange': '#fcb813',
    'grey': '#e1deda',
    'brown': '#98876e',
    'black': '#403a48',
}
BAND_PALETTE = [
    CABBI_COLORS['blue'],   # 6k
    CABBI_COLORS['teal'],   # 10k
    CABBI_COLORS['green'],  # 15k
]

# User-stated availability (acres) — same order as band_plot.ACRE_BANDS
CATEGORIES = [
    'Current\ncommercial',
    'Future trial\n10k acres',
    'Future trial\n15k acres',
]
ACRES = np.array([6000.0, 10000.0, 15000.0])
COLORS = BAND_PALETTE

FONT_PT = 12
LABEL_PT = 14
NOTE_PT = 8


def _out_dir() -> Path:
    here = Path(__file__).resolve().parent
    return here / 'manuscript_figures'


def main():
    plt.rcParams.update({
        'font.family': 'Arial',
        'font.size': FONT_PT,
        'axes.labelsize': LABEL_PT,
        'xtick.labelsize': FONT_PT,
        'ytick.labelsize': FONT_PT,
        'axes.unicode_minus': False,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })

    fig, ax = plt.subplots(1, 1, figsize=(6.2, 4.6))
    x = np.arange(len(CATEGORIES))
    bars = ax.bar(
        x, ACRES / 1000.0,
        width=0.62,
        color=COLORS,
        edgecolor=CABBI_COLORS['black'],
        linewidth=0.9,
        zorder=3,
    )
    for xi, acres in zip(x, ACRES):
        ax.text(
            xi, acres / 1000.0 + 0.35,
            f'{acres/1000:.0f}k',
            ha='center', va='bottom',
            fontsize=FONT_PT, fontweight='bold',
            color=CABBI_COLORS['black'],
        )

    ax.set_xticks(x)
    ax.set_xticklabels(CATEGORIES)
    ax.set_ylabel('CoverCress acreage [10³ acres]', fontsize=LABEL_PT, fontweight='bold')
    ax.set_ylim(0, 18)
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis='y', color=CABBI_COLORS['grey'], linewidth=0.8, zorder=0)

    legend_handles = [
        Patch(facecolor=BAND_PALETTE[0], edgecolor=CABBI_COLORS['black'],
              label='6k acres · commercial (planted)'),
        Patch(facecolor=BAND_PALETTE[1], edgecolor=CABBI_COLORS['black'],
              label='10k acres · future trial'),
        Patch(facecolor=BAND_PALETTE[2], edgecolor=CABBI_COLORS['black'],
              label='15k acres · future trial'),
    ]
    ax.legend(
        handles=legend_handles, loc='upper left', frameon=False,
        fontsize=FONT_PT - 1,
    )

    fig.text(
        0.52, 0.02,
        'note: current commercial ≈ 6,000 acres; 10k and 15k acre scales are '
        'future trial targets and are not yet commercialized.',
        ha='center', va='bottom', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
    )
    fig.subplots_adjust(left=0.14, right=0.98, top=0.92, bottom=0.18)

    out = _out_dir()
    out.mkdir(parents=True, exist_ok=True)
    stem = out / 'covercress_availability_acres'
    for ext in ('png', 'pdf', 'svg'):
        kw = dict(bbox_inches='tight', facecolor='white')
        if ext == 'png':
            kw['dpi'] = 300
        fig.savefig(Path(f'{stem}.{ext}'), **kw)
        print(f'wrote {stem}.{ext}')


if __name__ == '__main__':
    main()
