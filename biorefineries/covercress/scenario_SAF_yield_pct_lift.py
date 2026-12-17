#!/usr/bin/env python3
"""% SAF yield lift: agile vs matched standalone soy (Guest / CABBI style)."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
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

# Fallback medians [10^6 kg/yr]
MED = {
    'S1': 1.4815, 'S2': 1.5856,
    'S3': 1.5089, 'S4': 1.5026,
    'S5': 1.5574, 'S6': 1.6248,
}
PAIR_META = [
    # label, agile code, soy code, color
    ('S2 vs S1\n(meal)', 'S2', 'S1', CABBI_COLORS['teal']),
    ('S5 vs S3\n(alkaline)', 'S5', 'S3', CABBI_COLORS['orange']),
    ('S6 vs S4\n(EAP)', 'S6', 'S4', CABBI_COLORS['brown']),
]


def _out_dir() -> Path:
    return Path(__file__).resolve().parent / 'manuscript_figures'


def _load_medians() -> dict[str, float]:
    xlsx = (
        Path(__file__).resolve().parent
        / 'analyses' / 'results' / 'scenario_comparison'
        / 'ua_scenario_percentiles.xlsx'
    )
    if not xlsx.is_file():
        return MED
    df = pd.read_excel(xlsx)
    df['scenario'] = df['scenario'].astype(str).str.strip()
    order = [
        'soy meal', 'agile meal', 'soy alkaline',
        'soy EAP', 'agile alkaline', 'agile EAP',
    ]
    codes = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6']
    by = df.set_index('scenario')
    return {c: float(by.loc[n, 'yield_mm_med']) for c, n in zip(codes, order)}


def main():
    med = _load_medians()
    labels, pcts, colors, details = [], [], [], []
    for lab, ag, soy, col in PAIR_META:
        pct = (med[ag] / med[soy] - 1.0) * 100.0
        labels.append(lab)
        pcts.append(pct)
        colors.append(col)
        details.append((ag, soy, med[ag], med[soy], pct))

    plt.rcParams.update({
        'font.family': 'Arial',
        'font.size': FONT_PT,
        'axes.unicode_minus': False,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })

    fig, ax = plt.subplots(1, 1, figsize=(6.5, 4.6))
    x = np.arange(len(labels))
    bars = ax.bar(
        x, pcts, width=0.55,
        color=colors, edgecolor=CABBI_COLORS['black'],
        linewidth=0.9, zorder=3,
    )
    ax.axhline(0, color=CABBI_COLORS['black'], lw=0.9, zorder=2)

    for xi, pct in zip(x, pcts):
        ax.text(
            xi, pct + 0.25, f'+{pct:.1f}%',
            ha='center', va='bottom', fontsize=FONT_PT,
            fontweight='bold', color=CABBI_COLORS['black'],
        )

    ax.set_xticks(x, labels, fontweight='bold')
    ax.set_ylabel(
        r'SAF yield lift vs standalone [%]',
        fontsize=LABEL_PT, fontweight='bold',
    )
    ax.set_ylim(0, max(pcts) * 1.28)
    ax.set_title(
        'Agile vs standalone soybean — SAF yield increase',
        fontsize=LABEL_PT, fontweight='bold',
    )
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    for lab in ax.get_yticklabels():
        lab.set_fontweight('bold')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis='y', color=CABBI_COLORS['grey'], lw=0.8, zorder=0)

    fig.text(
        0.52, 0.02,
        'note: % = (agile median − soy median) / soy median × 100; '
        'medians from ua_scenario_percentiles.xlsx (N = 1000). '
        + '; '.join(
            f'{ag}/{soy} = {agv:.3f}/{soyv:.3f}'
            for ag, soy, agv, soyv, _ in details
        )
        + '.',
        ha='center', va='bottom', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
    )
    fig.subplots_adjust(left=0.14, right=0.98, top=0.88, bottom=0.18)

    out = _out_dir()
    out.mkdir(parents=True, exist_ok=True)
    stem = out / 'scenario_SAF_yield_pct_lift'
    for ext in ('png', 'pdf', 'svg'):
        kw = dict(bbox_inches='tight', facecolor='white')
        if ext == 'png':
            kw['dpi'] = 300
        fig.savefig(Path(f'{stem}.{ext}'), **kw)
        print(f'wrote {stem}.{ext}')

    for ag, soy, agv, soyv, pct in details:
        print(f'{ag} vs {soy}: +{pct:.1f}%  ({agv:.4f} / {soyv:.4f})')


if __name__ == '__main__':
    main()
