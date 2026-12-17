#!/usr/bin/env python3
"""Six-scenario MPSP figure from UA percentiles (Guest / CABBI style).

Reads percentiles from:
  covercress/analyses/results/scenario_comparison/ua_scenario_percentiles.xlsx
(produced by extract_UA_scenario_stats.py). Falls back to hardcoded table values
if the workbook is missing.

Boxes = 5th–95th; whiskers = 0th–100th; white diamond = median.
Scenario order S1→S6 top to bottom.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator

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

FONT_PT = 12
LABEL_PT = 14
NOTE_PT = 8
TAG_PT = 10
MAX_FIG_W_IN = 7.0

MPSP_XLABEL = r'MPSP [$\mathrm{\$}\!\cdot\!\mathrm{L}^{-1}$]'

SCENARIO_ORDER = [
    'soy meal',
    'agile meal',
    'soy alkaline',
    'soy EAP',
    'agile alkaline',
    'agile EAP',
]
SCENARIOS = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6']
SCENARIO_COLORS = [
    CABBI_COLORS['blue'],
    CABBI_COLORS['teal'],
    CABBI_COLORS['green'],
    CABBI_COLORS['teal_green'],
    CABBI_COLORS['orange'],
    CABBI_COLORS['brown'],
]
LEGEND_LABELS = [
    'S1 · soy meal (single plant)',
    'S2 · agile meal (soy + CoverCress)',
    'S3 · soy alkaline protein',
    'S4 · soy EAP protein',
    'S5 · agile alkaline protein',
    'S6 · agile EAP protein',
]

# Hardcoded fallback matching the UA percentile table / attached screenshot
FALLBACK_MPSP = {
    'soy meal': {
        'p0': 2.528474, 'p5': 2.634931, 'med': 2.787879,
        'p75': 2.869982, 'p95': 2.977131, 'p100': 3.112301,
    },
    'agile meal': {
        'p0': 1.38268, 'p5': 1.845911, 'med': 2.476839,
        'p75': 2.747304, 'p95': 3.085246, 'p100': 3.65985,
    },
    'soy alkaline': {
        'p0': -10.5884, 'p5': -8.62108, 'med': -3.11805,
        'p75': -0.48054, 'p95': 1.767561, 'p100': 3.254602,
    },
    'soy EAP': {
        'p0': -20.4757, 'p5': -18.2592, 'med': -9.94959,
        'p75': -5.53554, 'p95': -1.81788, 'p100': -0.17811,
    },
    'agile alkaline': {
        'p0': -8.78524, 'p5': -6.94788, 'med': -2.5014,
        'p75': -0.10153, 'p95': 1.891421, 'p100': 3.770636,
    },
    'agile EAP': {
        'p0': -17.8029, 'p5': -15.6053, 'med': -8.42979,
        'p75': -4.60654, 'p95': -1.39571, 'p100': 0.237268,
    },
}
FALLBACK_N = 1000

SOYBEAN_SAF_MPSP_USD_PER_L = (1.82, 2.43)

QKEYS = ('p0', 'p5', 'med', 'p75', 'p95', 'p100')

# Matched soy (standalone) vs agile pairs
MATCHED_PAIRS = (
    ('S2', 'S1', 'meal'),
    ('S5', 'S3', 'alkaline'),
    ('S6', 'S4', 'EAP'),
)


def _comparison_xlsx() -> Path:
    here = Path(__file__).resolve().parent
    for p in (here, *here.parents):
        if p.name == 'biorefineries':
            return (
                p / 'covercress' / 'analyses' / 'results'
                / 'scenario_comparison' / 'ua_scenario_percentiles.xlsx'
            )
    return (
        here / 'analyses' / 'results'
        / 'scenario_comparison' / 'ua_scenario_percentiles.xlsx'
    )


def _out_dir() -> Path:
    here = Path(__file__).resolve().parent
    for p in (here, *here.parents):
        if p.name == 'biorefineries':
            return p / 'covercress' / 'manuscript_figures'
    return here / 'manuscript_figures'


def load_mpsp_stats(xlsx: Path | None):
    """Return (MPSP_STATS list of dicts, N, source_label) in SCENARIO_ORDER."""
    if xlsx is not None and xlsx.is_file():
        df = pd.read_excel(xlsx)
        df['scenario'] = df['scenario'].astype(str).str.strip()
        by = df.set_index('scenario')
        records = []
        n_vals = []
        for name in SCENARIO_ORDER:
            if name not in by.index:
                records.append({k: float('nan') for k in QKEYS})
                n_vals.append(None)
                print(f'Missing scenario in xlsx: {name}')
                continue
            row = by.loc[name]
            records.append({k: float(row[f'mpsp_{k}']) for k in QKEYS})
            n_vals.append(
                int(row['n']) if 'n' in row.index and pd.notna(row['n']) else None
            )
        n = next((v for v in n_vals if v is not None), FALLBACK_N)
        return records, n, str(xlsx)

    records = [dict(FALLBACK_MPSP[name]) for name in SCENARIO_ORDER]
    return records, FALLBACK_N, 'hardcoded FALLBACK_MPSP'


def stats_to_bxp(records):
    # Box = 5th–95th; whiskers = 0th–100th (p75 kept in dict for tables only)
    return [
        {
            'whislo': r['p0'],
            'q1': r['p5'],
            'med': r['med'],
            'q3': r['p95'],
            'whishi': r['p100'],
        }
        for r in records
    ]


def style_axis(ax):
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    ax.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax.tick_params(axis='x', which='major', direction='inout', length=7, width=1.0,
                   labelsize=FONT_PT)
    ax.tick_params(axis='x', which='minor', direction='inout', length=4, width=0.8)
    ax.tick_params(axis='y', which='major', direction='inout', length=7, width=1.0,
                   labelsize=FONT_PT)
    ax.tick_params(axis='y', which='minor', direction='inout', length=4, width=0.8)

    sec_x = ax.secondary_xaxis('top')
    sec_y = ax.secondary_yaxis('right')
    sec_x.xaxis.set_major_locator(ax.xaxis.get_major_locator())
    sec_x.xaxis.set_minor_locator(ax.xaxis.get_minor_locator())
    sec_y.yaxis.set_major_locator(ax.yaxis.get_major_locator())
    sec_y.yaxis.set_minor_locator(ax.yaxis.get_minor_locator())
    sec_x.tick_params(axis='x', which='major', direction='in', length=7, width=1.0,
                      labeltop=False)
    sec_x.tick_params(axis='x', which='minor', direction='in', length=4, width=0.8,
                      labeltop=False)
    sec_y.tick_params(axis='y', which='major', direction='in', length=7, width=1.0,
                      labelright=False)
    sec_y.tick_params(axis='y', which='minor', direction='in', length=4, width=0.8,
                      labelright=False)

    ax.grid(axis='x', color=CABBI_COLORS['grey'], linewidth=0.8)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color(CABBI_COLORS['black'])
        spine.set_linewidth(1.0)


def mark_range_tags(ax, lo, hi, tag_lo, tag_hi, *, color=None, fontsize=TAG_PT):
    if color is None:
        color = CABBI_COLORS['brown']
    ax.annotate(
        tag_lo, xy=(lo, 1.0), xycoords=('data', 'axes fraction'),
        xytext=(-4, 3), textcoords='offset points',
        ha='right', va='bottom', fontsize=fontsize, color=color,
        clip_on=False, annotation_clip=False,
    )
    ax.annotate(
        tag_hi, xy=(hi, 1.0), xycoords=('data', 'axes fraction'),
        xytext=(4, 3), textcoords='offset points',
        ha='left', va='bottom', fontsize=fontsize, color=color,
        clip_on=False, annotation_clip=False,
    )


def draw_mpsp(ax, records):
    y_positions = list(range(len(SCENARIOS) - 1, -1, -1))
    artists = ax.bxp(
        stats_to_bxp(records), positions=y_positions, widths=0.42, vert=False,
        patch_artist=True, showfliers=False, manage_ticks=False,
        medianprops=dict(color='none', linewidth=0),
        whiskerprops=dict(color=CABBI_COLORS['black'], linewidth=0.9),
        capprops=dict(color=CABBI_COLORS['black'], linewidth=0.9),
        boxprops=dict(edgecolor=CABBI_COLORS['black'], linewidth=0.8),
    )
    for box, color in zip(artists['boxes'], SCENARIO_COLORS):
        box.set_facecolor(color)
        box.set_alpha(0.85)

    medians = [float(r['med']) for r in records]
    ax.scatter(
        medians, y_positions, marker='D', s=36,
        facecolor='white', edgecolor=CABBI_COLORS['black'],
        linewidth=0.9, zorder=6,
    )

    ax.set_yticks(y_positions, SCENARIOS)
    ax.set_ylim(-0.55, len(SCENARIOS) - 0.45)

    finite = [v for r in records for v in (r['p0'], r['p100']) if v == v]
    lo = min(finite) if finite else -22.0
    hi = max(finite) if finite else 4.6
    pad = 0.04 * (hi - lo) if hi > lo else 1.0
    ax.set_xlim(lo - pad, hi + pad)

    ax.set_xlabel(MPSP_XLABEL, fontsize=LABEL_PT, fontweight='bold')
    ax.set_ylabel('scenario', fontsize=LABEL_PT, fontweight='bold')
    style_axis(ax)
    return medians


def main():
    xlsx = _comparison_xlsx()
    MPSP_STATS, n, source = load_mpsp_stats(xlsx if xlsx.is_file() else None)
    print(f'data source: {source}')

    plt.rcParams.update({
        'font.family': 'Arial',
        'font.size': FONT_PT,
        'axes.labelsize': LABEL_PT,
        'xtick.labelsize': FONT_PT,
        'ytick.labelsize': FONT_PT,
        'legend.fontsize': FONT_PT,
        'axes.unicode_minus': False,
        'mathtext.fontset': 'custom',
        'mathtext.rm': 'Arial',
        'mathtext.it': 'Arial:italic',
        'mathtext.bf': 'Arial:bold',
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })

    fig, ax = plt.subplots(1, 1, figsize=(MAX_FIG_W_IN, 5.0))

    m1, m2 = SOYBEAN_SAF_MPSP_USD_PER_L
    ax.axvspan(
        m1, m2, facecolor=CABBI_COLORS['grey'], alpha=0.55,
        edgecolor=CABBI_COLORS['brown'], hatch='///', linewidth=0.8, zorder=0,
    )
    ax.axvline(m1, color=CABBI_COLORS['brown'], linestyle='--', linewidth=1.2, zorder=1)
    ax.axvline(m2, color=CABBI_COLORS['brown'], linestyle='--', linewidth=1.2, zorder=1)
    ax.axvline(0, color=CABBI_COLORS['black'], linewidth=0.9, zorder=1)

    medians = draw_mpsp(ax, MPSP_STATS)
    mark_range_tags(ax, m1, m2, r'$m_1$', r'$m_2$')

    legend_handles = [
        Patch(facecolor=SCENARIO_COLORS[i], edgecolor=CABBI_COLORS['black'],
              label=LEGEND_LABELS[i])
        for i in range(len(SCENARIOS))
    ]
    fig.legend(
        handles=legend_handles, loc='lower center', ncol=2, frameon=False,
        bbox_to_anchor=(0.52, 0.90), fontsize=FONT_PT - 1,
        handlelength=1.2, columnspacing=1.0, handletextpad=0.5,
    )

    n_note = rf'$N={n}$' if n is not None else 'UA'
    fig.text(
        0.52, 0.02,
        r'note: boxes = 5th–95th; whiskers = 0th–100th; diamond = median; '
        rf'$m_1$–$m_2$ = soybean-oil SAF market [{m1:.2f}–{m2:.2f} '
        r'$\mathrm{\$}\!\cdot\!\mathrm{L}^{-1}$]; '
        rf'{n_note} from scenario_comparison/ua_scenario_percentiles.xlsx.',
        ha='center', va='bottom', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
    )

    fig.subplots_adjust(left=0.10, right=0.98, top=0.78, bottom=0.16)

    out = _out_dir()
    out.mkdir(parents=True, exist_ok=True)
    stem = out / 'scenario_MPSP_comparison'
    for ext in ('png', 'svg', 'pdf'):
        kw = dict(bbox_inches='tight', facecolor='white')
        if ext == 'png':
            kw['dpi'] = 300
        fig.savefig(Path(f'{stem}.{ext}'), **kw)
        print(f'wrote {stem}.{ext}')

    med_by_code = dict(zip(SCENARIOS, medians))
    print('median MPSP [$/L]:')
    for code, name, med in zip(SCENARIOS, SCENARIO_ORDER, medians):
        print(f'  {code} ({name}): {med:.6f}')

    print('agile vs standalone (median Δ = agile − soy):')
    for ag_code, soy_code, label in MATCHED_PAIRS:
        ag = med_by_code[ag_code]
        soy = med_by_code[soy_code]
        delta = ag - soy
        pct = (ag / soy - 1.0) * 100.0 if soy != 0 else float('nan')
        print(
            f'  {ag_code} vs {soy_code} ({label}): '
            f'Δ = {delta:+.6f} $/L  ({pct:+.2f}%); '
            f'{ag:.6f} vs {soy:.6f}'
        )


if __name__ == '__main__':
    main()
