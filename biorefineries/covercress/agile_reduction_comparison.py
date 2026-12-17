"""Six-scenario MPSP and economic-allocation CI figure (CABBI + UA label style).

Reads percentiles from:
  covercress/analyses/results/scenario_comparison/ua_scenario_percentiles.xlsx
(produced by extract_UA_scenario_stats.py). Re-run extractor after soy EAP/alkaline UA.

CI columns are ``ci_econ_*`` (economic allocation, not hybrid).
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
MAX_FIG_H_IN = 10.0

MPSP_XLABEL = r'MPSP [$\mathrm{\$}\!\cdot\!\mathrm{L}^{-1}$]'
CI_XLABEL = r'CI economic [$\mathrm{g\,CO}_{2}\mathrm{e}\!\cdot\!\mathrm{MJ}^{-1}$]'

# Order must match scenario names in ua_scenario_percentiles.xlsx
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

SOYBEAN_SAF_MPSP_USD_PER_L = (1.82, 2.43)
SOYBEAN_SAF_CI_RANGE = (28.0, 42.0)
JET_FUEL_CI_RANGE = (89.0, 95.0)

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


def load_stats(xlsx: Path):
    """Return (MPSP_STATS, CI_STATS) lists of dicts in SCENARIO_ORDER."""
    df = pd.read_excel(xlsx)
    df['scenario'] = df['scenario'].astype(str).str.strip()
    by = df.set_index('scenario')
    mpsp, ci = [], []
    for name in SCENARIO_ORDER:
        if name not in by.index:
            mpsp.append({k: float('nan') for k in QKEYS})
            ci.append({k: float('nan') for k in QKEYS})
            print(f'Missing scenario in xlsx: {name}')
            continue
        row = by.loc[name]
        mpsp.append({k: float(row[f'mpsp_{k}']) for k in QKEYS})
        # Prefer ci_econ_*; fall back to legacy ci_* if present
        if f'ci_econ_{QKEYS[0]}' in row.index:
            ci.append({k: float(row[f'ci_econ_{k}']) for k in QKEYS})
        else:
            ci.append({k: float(row[f'ci_{k}']) for k in QKEYS})
    return mpsp, ci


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


def draw_values(ax, records, xlim, xlabel, *, show_ylabels=True):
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
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel, fontsize=LABEL_PT, fontweight='bold')
    if show_ylabels:
        ax.set_ylabel('scenario', fontsize=LABEL_PT, fontweight='bold')
    else:
        ax.tick_params(axis='y', labelleft=False)
    style_axis(ax)


def main():
    xlsx = _comparison_xlsx()
    if not xlsx.is_file():
        raise FileNotFoundError(
            f'Missing {xlsx}\nRun extract_UA_scenario_stats.py first.'
        )
    MPSP_STATS, CI_STATS = load_stats(xlsx)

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

    fig, (ax_mpsp, ax_ci) = plt.subplots(
        1, 2, figsize=(MAX_FIG_W_IN, 5.4),
        gridspec_kw={'width_ratios': [1.05, 1], 'wspace': 0.18},
    )

    m1, m2 = SOYBEAN_SAF_MPSP_USD_PER_L
    ax_mpsp.axvspan(
        m1, m2, facecolor=CABBI_COLORS['grey'], alpha=0.55,
        edgecolor=CABBI_COLORS['brown'], hatch='///', linewidth=0.8, zorder=0,
    )
    ax_mpsp.axvline(m1, color=CABBI_COLORS['brown'], linestyle='--', linewidth=1.2, zorder=1)
    ax_mpsp.axvline(m2, color=CABBI_COLORS['brown'], linestyle='--', linewidth=1.2, zorder=1)
    draw_values(ax_mpsp, MPSP_STATS, (-22, 4.6), MPSP_XLABEL)
    ax_mpsp.axvline(0, color=CABBI_COLORS['black'], linewidth=0.9, zorder=1)
    mark_range_tags(ax_mpsp, m1, m2, r'$m_1$', r'$m_2$')

    b1, b2 = SOYBEAN_SAF_CI_RANGE
    f1, f2 = JET_FUEL_CI_RANGE
    ax_ci.axvspan(
        b1, b2, facecolor=CABBI_COLORS['grey'], alpha=0.55,
        edgecolor=CABBI_COLORS['brown'], hatch='///', linewidth=0.8, zorder=0,
    )
    ax_ci.axvline(b1, color=CABBI_COLORS['brown'], linestyle='--', linewidth=1.2, zorder=1)
    ax_ci.axvline(b2, color=CABBI_COLORS['brown'], linestyle='--', linewidth=1.2, zorder=1)
    ax_ci.axvspan(
        f1, f2, facecolor=CABBI_COLORS['grey'], alpha=0.35,
        edgecolor=CABBI_COLORS['brown'], hatch='\\\\\\', linewidth=0.8, zorder=0,
    )
    ax_ci.axvline(f1, color=CABBI_COLORS['brown'], linestyle='--', linewidth=1.2, zorder=1)
    ax_ci.axvline(f2, color=CABBI_COLORS['brown'], linestyle='--', linewidth=1.2, zorder=1)
    draw_values(ax_ci, CI_STATS, (0, 170), CI_XLABEL, show_ylabels=False)
    mark_range_tags(ax_ci, b1, b2, r'$b_1$', r'$b_2$')
    mark_range_tags(ax_ci, f1, f2, r'$f_1$', r'$f_2$')

    legend_handles = [
        Patch(facecolor=SCENARIO_COLORS[i], edgecolor=CABBI_COLORS['black'],
              label=LEGEND_LABELS[i])
        for i in range(len(SCENARIOS))
    ]
    fig.legend(
        handles=legend_handles, loc='lower center', ncol=2, frameon=False,
        bbox_to_anchor=(0.52, 0.88), fontsize=FONT_PT - 1,
        handlelength=1.2, columnspacing=1.0, handletextpad=0.5,
    )

    fig.text(
        0.52, 0.02,
        r'note: boxes = 5th–95th; whiskers = 0th–100th; diamond = median (UA). '
        rf'$m_1$–$m_2$ = soybean-oil SAF market [{m1:.2f}–{m2:.2f} $\mathrm{{\$}}\!\cdot\!\mathrm{{L}}^{{-1}}$]; '
        r'$b_1$–$b_2$ = soybean-oil SAF CI [28–42 $\mathrm{g\,CO}_{2}\mathrm{e}\!\cdot\!\mathrm{MJ}^{-1}$]; '
        r'$f_1$–$f_2$ = jet fuel CI [89–95 $\mathrm{g\,CO}_{2}\mathrm{e}\!\cdot\!\mathrm{MJ}^{-1}$]. '
        r'Stats from scenario_comparison/ua_scenario_percentiles.xlsx.',
        ha='center', va='bottom', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
    )

    fig.subplots_adjust(left=0.08, right=0.98, top=0.78, bottom=0.18, wspace=0.18)

    here = Path(__file__).resolve().parent
    out = None
    for p in (here, *here.parents):
        if p.name == 'biorefineries':
            out = p / 'covercress' / 'manuscript_figures'
            break
    if out is None:
        out = here.parents[2] / 'covercress' / 'manuscript_figures'
    out.mkdir(parents=True, exist_ok=True)

    fig.savefig(out / 'agile_reduction_comparison.png', dpi=300,
                bbox_inches='tight', facecolor='white')
    fig.savefig(out / 'agile_reduction_comparison.svg',
                bbox_inches='tight', facecolor='white')
    fig.savefig(out / 'agile_reduction_comparison.pdf',
                bbox_inches='tight', facecolor='white')
    print(f'wrote {out / "agile_reduction_comparison.png"}')


if __name__ == '__main__':
    main()
