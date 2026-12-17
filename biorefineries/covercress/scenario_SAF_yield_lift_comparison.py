#!/usr/bin/env python3
"""Matched soy vs agile SAF median yield pairs (Guest / CABBI style).

Reads medians from ua_scenario_percentiles.xlsx when available.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator

CABBI_COLORS = {
    'blue': '#82cfd0',
    'teal': '#00a996',
    'teal_green': '#1a8476',
    'green': '#007f3d',
    'orange': '#fcb813',
    'brown': '#98876e',
    'grey': '#e1deda',
    'black': '#403a48',
}

FONT_PT = 12
LABEL_PT = 14
NOTE_PT = 8

MED = {
    'S1': 1.4815,
    'S2': 1.5856,
    'S3': 1.5089,
    'S4': 1.5026,
    'S5': 1.5574,
    'S6': 1.6248,
}
NAMES = {
    'S1': 'soy meal',
    'S2': 'agile meal',
    'S3': 'soy alkaline',
    'S4': 'soy EAP',
    'S5': 'agile alkaline',
    'S6': 'agile EAP',
}
COLORS = {
    'S1': CABBI_COLORS['blue'],
    'S2': CABBI_COLORS['teal'],
    'S3': CABBI_COLORS['green'],
    'S4': CABBI_COLORS['teal_green'],
    'S5': CABBI_COLORS['orange'],
    'S6': CABBI_COLORS['brown'],
}


def _out_dir() -> Path:
    return Path(__file__).resolve().parent / 'manuscript_figures'


def _load_medians_from_xlsx() -> dict[str, float] | None:
    xlsx = (
        Path(__file__).resolve().parent
        / 'analyses' / 'results' / 'scenario_comparison'
        / 'ua_scenario_percentiles.xlsx'
    )
    if not xlsx.is_file():
        return None
    df = pd.read_excel(xlsx)
    df['scenario'] = df['scenario'].astype(str).str.strip()
    order = [
        'soy meal', 'agile meal', 'soy alkaline',
        'soy EAP', 'agile alkaline', 'agile EAP',
    ]
    codes = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6']
    by = df.set_index('scenario')
    return {code: float(by.loc[name, 'yield_mm_med']) for code, name in zip(codes, order)}


def main():
    med = _load_medians_from_xlsx() or MED
    lifts_matched = [
        ('S2 vs S1\n(meal)', med['S2'], med['S1'],
         (med['S2'] / med['S1'] - 1) * 100, COLORS['S2'], COLORS['S1']),
        ('S5 vs S3\n(alkaline)', med['S5'], med['S3'],
         (med['S5'] / med['S3'] - 1) * 100, COLORS['S5'], COLORS['S3']),
        ('S6 vs S4\n(EAP)', med['S6'], med['S4'],
         (med['S6'] / med['S4'] - 1) * 100, COLORS['S6'], COLORS['S4']),
    ]

    plt.rcParams.update({
        'font.family': 'Arial',
        'font.size': FONT_PT,
        'axes.unicode_minus': False,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })

    fig, ax = plt.subplots(1, 1, figsize=(7.0, 4.8))

    x = np.arange(len(lifts_matched))
    widths = 0.36
    soy_vals = [p[2] for p in lifts_matched]
    ag_vals = [p[1] for p in lifts_matched]
    pcts = [p[3] for p in lifts_matched]
    soy_colors = [p[5] for p in lifts_matched]
    ag_colors = [p[4] for p in lifts_matched]
    labels = [p[0] for p in lifts_matched]

    ax.bar(
        x - widths / 2, soy_vals, width=widths,
        color=soy_colors, edgecolor=CABBI_COLORS['black'],
        linewidth=0.9, zorder=3,
    )
    ax.bar(
        x + widths / 2, ag_vals, width=widths,
        color=ag_colors, edgecolor=CABBI_COLORS['black'],
        linewidth=0.9, zorder=3,
    )
    for xi, pct, agv in zip(x, pcts, ag_vals):
        ax.text(
            xi + widths / 2, agv + 0.03, f'+{pct:.1f}%',
            ha='center', va='bottom', fontsize=FONT_PT,
            fontweight='bold', color=CABBI_COLORS['black'],
        )

    ax.set_xticks(x, labels, fontweight='bold')
    ax.set_ylabel(
        r'SAF median yield [$10^{6}\,\mathrm{kg}\!\cdot\!\mathrm{yr}^{-1}$]',
        fontsize=LABEL_PT, fontweight='bold',
    )
    ax.set_ylim(0, max(ag_vals) * 1.22)
    ax.set_title(
        'Matched soy vs agile SAF yield',
        fontsize=LABEL_PT, fontweight='bold',
    )
    legend_handles = [
        Patch(facecolor=COLORS[c], edgecolor=CABBI_COLORS['black'],
              label=f'{c} · {NAMES[c]}')
        for c in ['S1', 'S2', 'S3', 'S4', 'S5', 'S6']
    ]
    ax.legend(
        handles=legend_handles, frameon=False, fontsize=FONT_PT - 1,
        loc='upper left', ncol=2, handlelength=1.2, columnspacing=1.0,
    )
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    for lab in ax.get_yticklabels():
        lab.set_fontweight('bold')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis='y', color=CABBI_COLORS['grey'], lw=0.8, zorder=0)

    best = max(MED, key=lambda c: med[c])
    fig.text(
        0.52, 0.02,
        'note: medians from ua_scenario_percentiles.xlsx (N = 1000). '
        f'S2 vs S1 +{pcts[0]:.1f}%; S5 vs S3 +{pcts[1]:.1f}%; S6 vs S4 +{pcts[2]:.1f}%. '
        f'Highest: {best} ({NAMES[best]}, {med[best]:.3f}).',
        ha='center', va='bottom', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
    )
    fig.subplots_adjust(left=0.14, right=0.98, top=0.88, bottom=0.18)

    out = _out_dir()
    out.mkdir(parents=True, exist_ok=True)
    stem = out / 'scenario_SAF_yield_lift_comparison'
    for ext in ('png', 'pdf', 'svg'):
        kw = dict(bbox_inches='tight', facecolor='white')
        if ext == 'png':
            kw['dpi'] = 300
        fig.savefig(Path(f'{stem}.{ext}'), **kw)
        print(f'wrote {stem}.{ext}')

    for label, ag, soy, pct, *_ in lifts_matched:
        print(f'{label.replace(chr(10), " ")}: +{pct:.1f}%  ({ag:.4f} vs {soy:.4f})')


if __name__ == '__main__':
    main()
