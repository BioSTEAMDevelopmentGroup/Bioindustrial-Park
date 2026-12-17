#!/usr/bin/env python3
"""Paired SAF median yield comparison: standalone soy vs agile (Guest / CABBI).

Medians are read from ua_scenario_percentiles.xlsx written by
extract_UA_scenario_stats.py. Side-by-side bars for three matched pairs
with absolute yield on the y-axis and % lift annotations on agile bars.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import extract_UA_scenario_stats as extract  # noqa: E402

REFRESH_EXTRACT = True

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

SCENARIO_CODES = {
    'soy meal': 'S1',
    'agile meal': 'S2',
    'soy alkaline': 'S3',
    'soy EAP': 'S4',
    'agile alkaline': 'S5',
    'agile EAP': 'S6',
}

COLORS = {
    'S1': CABBI_COLORS['blue'],
    'S2': CABBI_COLORS['teal'],
    'S3': CABBI_COLORS['green'],
    'S4': CABBI_COLORS['teal_green'],
    'S5': CABBI_COLORS['orange'],
    'S6': CABBI_COLORS['brown'],
}

LEGEND_LABELS = {
    'S1': 'S1 · soy meal (single plant)',
    'S2': 'S2 · agile meal (soy + CoverCress)',
    'S3': 'S3 · soy alkaline protein',
    'S4': 'S4 · soy EAP protein',
    'S5': 'S5 · agile alkaline protein',
    'S6': 'S6 · agile EAP protein',
}

# Matched pairs: (x-label, soy code, agile code)
PAIRS = [
    ('Meal', 'S1', 'S2'),
    ('Alkaline protein', 'S3', 'S5'),
    ('EAP protein', 'S4', 'S6'),
]


def _out_dir() -> Path:
    return HERE / 'manuscript_figures'


def load_medians():
    """UA median SAF yields [10^6 kg/yr] keyed by S-code, plus sample counts."""
    if REFRESH_EXTRACT:
        path = extract.main()
    else:
        path = extract.COMPARISON_DIR / 'ua_scenario_percentiles.xlsx'
    df = pd.read_excel(path)

    med, n = {}, {}
    for r in df.itertuples():
        code = SCENARIO_CODES.get(r.scenario)
        if code is None:
            continue
        if pd.isna(r.yield_mm_med):
            raise ValueError(f'No SAF yield median for {r.scenario} ({r.source_file})')
        med[code] = float(r.yield_mm_med)
        n[code] = int(r.n)
        print(f'{code} {r.scenario:15s} {med[code]:.4f}  n={n[code]}  <- {r.source_file}')

    missing = sorted(set(SCENARIO_CODES.values()) - set(med))
    if missing:
        raise ValueError(f'Missing scenarios in {path.name}: {missing}')
    return med, n


def main():
    MED, N = load_medians()
    n_values = sorted(set(N.values()))
    n_label = str(n_values[0]) if len(n_values) == 1 else '/'.join(map(str, n_values))

    lifts = []
    for label, soy, ag in PAIRS:
        soy_v = MED[soy]
        ag_v = MED[ag]
        pct = (ag_v / soy_v - 1.0) * 100.0
        lifts.append((label, soy, ag, soy_v, ag_v, pct))

    plt.rcParams.update({
        'font.family': 'Arial',
        'font.size': FONT_PT,
        'axes.unicode_minus': False,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })

    fig, ax = plt.subplots(1, 1, figsize=(7.0, 4.8))

    x = np.arange(len(lifts))
    width = 0.36
    soy_vals = [p[3] for p in lifts]
    ag_vals = [p[4] for p in lifts]
    pcts = [p[5] for p in lifts]
    soy_colors = [COLORS[p[1]] for p in lifts]
    ag_colors = [COLORS[p[2]] for p in lifts]
    tick_labels = [p[0] for p in lifts]

    ax.bar(
        x - width / 2, soy_vals, width=width,
        color=soy_colors, edgecolor=CABBI_COLORS['black'],
        linewidth=0.9, zorder=3,
    )
    ax.bar(
        x + width / 2, ag_vals, width=width,
        color=ag_colors, edgecolor=CABBI_COLORS['black'],
        linewidth=0.9, zorder=3,
    )
    for xi, pct, agv in zip(x, pcts, ag_vals):
        ax.text(
            xi + width / 2, agv + 0.025, f'{pct:+.1f}%',
            ha='center', va='bottom', fontsize=FONT_PT,
            fontweight='bold', color=CABBI_COLORS['black'],
        )

    ax.set_xticks(x, tick_labels, fontweight='bold')
    ax.set_ylabel(
        r'SAF median yield [$10^{6}\,\mathrm{kg}\!\cdot\!\mathrm{yr}^{-1}$]',
        fontsize=LABEL_PT, fontweight='bold',
    )
    ax.set_ylim(0, max(ag_vals) * 1.22)
    ax.set_title(
        'Matched soy vs agile SAF median yield',
        fontsize=LABEL_PT, fontweight='bold',
    )

    legend_handles = [
        Patch(
            facecolor=COLORS[c], edgecolor=CABBI_COLORS['black'],
            label=LEGEND_LABELS[c],
        )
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

    fig.text(
        0.52, 0.02,
        f'note: UA medians (N = {n_label}). % lift = (agile − soy) / soy × 100. '
        f'S2 vs S1 {pcts[0]:+.1f}%; S5 vs S3 {pcts[1]:+.1f}%; '
        f'S6 vs S4 {pcts[2]:+.1f}%.',
        ha='center', va='bottom', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
    )
    fig.subplots_adjust(left=0.14, right=0.98, top=0.88, bottom=0.18)

    out = _out_dir()
    out.mkdir(parents=True, exist_ok=True)
    stem = out / 'scenario_SAF_yield_median_comparison'
    for ext in ('png', 'pdf', 'svg'):
        kw = dict(bbox_inches='tight', facecolor='white')
        if ext == 'png':
            kw['dpi'] = 300
        fig.savefig(Path(f'{stem}.{ext}'), **kw)
        print(f'wrote {stem}.{ext}')

    for label, soy, ag, soy_v, ag_v, pct in lifts:
        print(f'{ag} vs {soy} ({label}): {pct:+.1f}%  ({ag_v:.4f} vs {soy_v:.4f})')


if __name__ == '__main__':
    main()