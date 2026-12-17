"""Six-scenario TAC [$/L] figure from UA percentiles (Guest / CABBI style).

Reads percentiles from:
  covercress/analyses/results/scenario_comparison/ua_scenario_percentiles.xlsx
(produced by extract_UA_scenario_stats.py).

TAC reconstruction (when not explicit in UA books)::
  FCI = TCI / 1.05
  TAC = AOC + FCI / 30   (then converted to $/L)

Boxes = 5th–95th; whiskers = 0th–100th; white diamond = median.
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
MAX_FIG_W_IN = 7.0

TAC_XLABEL = r'Total annualized cost [$\mathrm{\$}\!\cdot\!\mathrm{L}^{-1}$]'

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

QKEYS = ('p0', 'p5', 'med', 'p75', 'p95', 'p100')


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


def load_tac_stats(xlsx: Path):
    """Return (TAC_STATS list of dicts, N) in SCENARIO_ORDER."""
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
        records.append({k: float(row[f'tac_L_{k}']) for k in QKEYS})
        n_vals.append(int(row['n']) if 'n' in row.index and pd.notna(row['n']) else None)
    n = next((v for v in n_vals if v is not None), None)
    return records, n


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


def draw_tac(ax, records):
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
    lo = min(finite) if finite else 0.0
    hi = max(finite) if finite else 1.0
    pad = 0.04 * (hi - lo) if hi > lo else 1.0
    ax.set_xlim(max(0.0, lo - pad), hi + pad)

    ax.set_xlabel(TAC_XLABEL, fontsize=LABEL_PT, fontweight='bold')
    ax.set_ylabel('scenario', fontsize=LABEL_PT, fontweight='bold')
    style_axis(ax)
    return medians


def main():
    xlsx = _comparison_xlsx()
    if not xlsx.is_file():
        raise FileNotFoundError(
            f'Missing {xlsx}\nRun extract_UA_scenario_stats.py first.'
        )
    TAC_STATS, n = load_tac_stats(xlsx)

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
    medians = draw_tac(ax, TAC_STATS)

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
        r'note: TAC = AOC + FCI/30, FCI = TCI/1.05; '
        r'boxes = 5th–95th; whiskers = 0th–100th; diamond = median; '
        rf'{n_note} from scenario_comparison/ua_scenario_percentiles.xlsx.',
        ha='center', va='bottom', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
    )

    fig.subplots_adjust(left=0.10, right=0.98, top=0.78, bottom=0.16)

    out = _out_dir()
    out.mkdir(parents=True, exist_ok=True)
    stem = out / 'scenario_TAC_comparison'
    for ext in ('png', 'svg', 'pdf'):
        kw = dict(bbox_inches='tight', facecolor='white')
        if ext == 'png':
            kw['dpi'] = 300
        fig.savefig(Path(f'{stem}.{ext}'), **kw)
        print(f'wrote {stem}.{ext}')

    print('median TAC [$/L]:')
    for code, name, med in zip(SCENARIOS, SCENARIO_ORDER, medians):
        print(f'  {code} ({name}): {med:.4f}')


if __name__ == '__main__':
    main()
