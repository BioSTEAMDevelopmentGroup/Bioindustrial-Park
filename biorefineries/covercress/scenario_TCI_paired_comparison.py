#!/usr/bin/env python3
"""Matched-pair TCI comparison: standalone soy vs agile (soy + CoverCress).

(a) Dumbbell: median TCI per pathway (meal, alkaline protein, EAP protein),
    5th–95th percentile bars, standalone and agile joined by a line.
(b) Additional capital for agile relative to its standalone match
    [10^6 $ and %], from medians.

Reads ua_scenario_percentiles.xlsx (extract_UA_scenario_stats.py).
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator

from scenario_MPSP_comparison import (
    CABBI_COLORS, FONT_PT, LABEL_PT, NOTE_PT, _comparison_xlsx, _out_dir,
)

# (pathway label, standalone scenario, agile scenario, standalone code, agile code)
PAIRS = [
    ('Meal', 'soy meal', 'agile meal', 'S1', 'S2'),
    ('Alkaline protein', 'soy alkaline', 'agile alkaline', 'S3', 'S5'),
    ('EAP protein', 'soy EAP', 'agile EAP', 'S4', 'S6'),
]
COLOR_STANDALONE = CABBI_COLORS['green']
COLOR_AGILE = CABBI_COLORS['orange']
TCI_LABEL = r'Total capital investment [10$^{6}$ \$]'
DELTA_LABEL = r'Additional TCI for agile [10$^{6}$ \$]'


def load(xlsx):
    df = pd.read_excel(xlsx)
    df['scenario'] = df['scenario'].astype(str).str.strip()
    by = df.set_index('scenario')
    get = lambda name: {k: float(by.loc[name, f'tci_mm_{k}']) for k in ('p5', 'med', 'p95')}
    n = int(by['n'].min())
    return [(label, get(soy), get(ag), c_soy, c_ag) for label, soy, ag, c_soy, c_ag in PAIRS], n


def style(ax, grid_axis='x'):
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    ax.tick_params(axis='both', which='major', direction='inout', length=7, width=1.0,
                   labelsize=FONT_PT)
    ax.tick_params(axis='x', which='minor', direction='inout', length=4, width=0.8)
    ax.tick_params(axis='y', which='both', length=0)
    ax.grid(axis=grid_axis, color=CABBI_COLORS['grey'], linewidth=0.8)
    ax.set_axisbelow(True)
    for side, spine in ax.spines.items():
        spine.set_color(CABBI_COLORS['black'])
        spine.set_linewidth(1.0)
        spine.set_visible(side in ('left', 'bottom'))


def draw_dumbbell(ax, rows):
    offset = 0.14
    ys = list(range(len(rows) - 1, -1, -1))
    for (label, soy, ag, c_soy, c_ag), y in zip(rows, ys):
        ax.plot([soy['med'], ag['med']], [y + offset, y - offset],
                color=CABBI_COLORS['black'], linewidth=1.0, zorder=2)
        for stats, dy, color, code in ((soy, offset, COLOR_STANDALONE, c_soy),
                                       (ag, -offset, COLOR_AGILE, c_ag)):
            ax.errorbar(stats['med'], y + dy,
                        xerr=[[stats['med'] - stats['p5']], [stats['p95'] - stats['med']]],
                        fmt='o', ms=9, color=color, mec=CABBI_COLORS['black'], mew=0.9,
                        ecolor=color, elinewidth=2.2, capsize=4, capthick=1.4, zorder=4)
            ax.annotate(code, (stats['p95'], y + dy), xytext=(6, 0), textcoords='offset points',
                        va='center', ha='left', fontsize=FONT_PT - 2,
                        color=CABBI_COLORS['black'])
    ax.set_yticks(ys, [r[0] for r in rows])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    lo = min(r[1]['p5'] for r in rows)
    hi = max(r[2]['p95'] for r in rows)
    ax.set_xlim(max(0.0, lo - 6), hi + 6)
    ax.set_xlabel(TCI_LABEL, fontsize=LABEL_PT, fontweight='bold')
    style(ax)
    ax.text(-0.02, 1.04, '(a)', transform=ax.transAxes, fontsize=LABEL_PT,
            fontweight='bold', ha='right', va='bottom')


def draw_delta(ax, rows):
    ys = list(range(len(rows) - 1, -1, -1))
    deltas = []
    for (label, soy, ag, *_), y in zip(rows, ys):
        d = ag['med'] - soy['med']
        pct = 100.0 * d / soy['med']
        deltas.append((label, soy['med'], ag['med'], d, pct))
        ax.barh(y, d, height=0.5, color=COLOR_AGILE, edgecolor=CABBI_COLORS['black'],
                linewidth=0.8, alpha=0.9, zorder=3)
        ax.annotate(f'+{d:.1f}  (+{pct:.1f}%)', (d, y), xytext=(5, 0),
                    textcoords='offset points', va='center', ha='left', fontsize=FONT_PT - 1,
                    color=CABBI_COLORS['black'])
    ax.axvline(0, color=CABBI_COLORS['black'], linewidth=1.0)
    ax.set_yticks(ys, ['' for _ in rows])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlim(0, max(d[3] for d in deltas) * 1.9)
    ax.set_xlabel(DELTA_LABEL, fontsize=LABEL_PT, fontweight='bold')
    style(ax)
    ax.text(-0.02, 1.04, '(b)', transform=ax.transAxes, fontsize=LABEL_PT,
            fontweight='bold', ha='right', va='bottom')
    return deltas


def main():
    rows, n = load(_comparison_xlsx())
    plt.rcParams.update({
        'font.family': 'Arial', 'font.size': FONT_PT, 'axes.unicode_minus': False,
        'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial',
        'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
        'pdf.fonttype': 42, 'ps.fonttype': 42,
    })
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(10.0, 4.2), gridspec_kw={'width_ratios': [1.6, 1.0], 'wspace': 0.08},
    )
    draw_dumbbell(ax_a, rows)
    deltas = draw_delta(ax_b, rows)

    fig.legend(
        handles=[
            Line2D([], [], marker='o', ls='', ms=9, color=COLOR_STANDALONE,
                   mec=CABBI_COLORS['black'], label='Standalone soybean plant'),
            Line2D([], [], marker='o', ls='', ms=9, color=COLOR_AGILE,
                   mec=CABBI_COLORS['black'], label='Agile plant (soybean + CoverCress)'),
        ],
        loc='lower center', ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.96),
        fontsize=FONT_PT - 1, handletextpad=0.4, columnspacing=1.6,
    )
    fig.text(
        0.5, -0.06,
        f'note: markers = median; bars = 5th–95th percentile; N={n} UA samples per scenario; '
        r'(b) = agile − standalone median TCI.',
        ha='center', va='bottom', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
    )

    out = _out_dir()
    out.mkdir(parents=True, exist_ok=True)
    stem = out / 'scenario_TCI_paired_comparison'
    for ext in ('png', 'pdf', 'svg'):
        kw = dict(bbox_inches='tight', facecolor='white')
        if ext == 'png':
            kw['dpi'] = 300
        fig.savefig(Path(f'{stem}.{ext}'), **kw)
    print(f'wrote {stem}.png/.pdf/.svg')

    print('median TCI [10^6 $]: standalone -> agile, difference')
    for label, soy, ag, d, pct in deltas:
        print(f'  {label:17s} {soy:6.2f} -> {ag:6.2f}   +{d:.2f} (+{pct:.1f}%)')


if __name__ == '__main__':
    main()
