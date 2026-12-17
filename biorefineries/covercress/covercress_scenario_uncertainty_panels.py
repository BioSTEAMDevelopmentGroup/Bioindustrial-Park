#!/usr/bin/env python3
"""Plot CoverCress MPSP by operating day with Monte Carlo percentile intervals.

Archived Monte Carlo raw data are used only for scenario configurations with
matching acreage/operating-day result files. Other scenarios are supplied points.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, FuncFormatter, MaxNLocator
import numpy as np
import pandas as pd
from biosteam.utils import CABBI_colors


HERE = Path(__file__).resolve().parent
RESULTS = HERE / 'results'
RESULTS.mkdir(parents=True, exist_ok=True)

# Use only established Guest Group and CABBI colors.
GUEST_COLORS = {
    'Green': '#79BF82', 'Blue': '#60C1CF', 'Orange': '#F98F60',
    'Dark Green': '#4D7E53', 'Dark Blue': '#35767F',
    'Dark Red': '#9C4B50', 'Dark Orange': '#A75F3E',
    'Purple': '#A280B9', 'Yellow': '#F3C354',
}


def _cabbi_hex(color):
    return '#{:02x}{:02x}{:02x}'.format(*np.rint(np.asarray(color) * 255).astype(int))


ACREAGE_COLORS = {
    6_000: GUEST_COLORS['Blue'],
    10_000: GUEST_COLORS['Dark Green'],
    15_000: GUEST_COLORS['Dark Orange'],
    3_000_000: _cabbi_hex(CABBI_colors.brown.RGBn),
}

SCENARIOS = [
    dict(id='S1', acres=6_000, cc_days=60, cc_flow=2_548, mpsp=1.00,
         panel=60, source=(
             'analyses/results/cat_recovery/2598_60_2000_6K/'
             '_covercress_agile_2026.11.4-19.33_2000sims_agile_1_full_evaluation.xlsx'
         )),
    dict(id='S2', acres=10_000, cc_days=60, cc_flow=4_246, mpsp=2.00,
         panel=60, source=(
             'analyses/results/cat_recovery/4325_60_OP_2000_10k/'
             '_covercress_agile_2026.11.5-11.27_2000sims_agile_1_full_evaluation.xlsx'
         )),
    dict(id='S3', acres=10_000, cc_days=100, cc_flow=2_548, mpsp=2.00,
         panel=100, source=(
             'analyses/results/cat_recovery/2598_op_100_2000_10k/'
             '_covercress_agile_2026.11.3-18.18_2000sims_agile_1_full_evaluation.xlsx'
         )),
    dict(id='S4', acres=10_000, cc_days=200, cc_flow=1_274, mpsp=1.00,
         panel=200, source=(
             'analyses/results/cat_recovery/1274_200_2000_10k/'
             '_covercress_agile_2026.11.5-13.13_2000sims_agile_1_full_evaluation.xlsx'
         )),
    dict(id='S5', acres=15_000, cc_days=60, cc_flow=6_370, mpsp=0.50,
         panel=60, source=(
             'analyses/results/cat_recovery/6370_60_2000_15k/'
             '_covercress_agile_2026.11.5-19.41_2000sims_agile_1_full_evaluation.xlsx'
         )),
    dict(id='S6', acres=15_000, cc_days=100, cc_flow=3_822, mpsp=0.70,
         panel=100, source=(
             'analyses/results/cat_recovery/3832_100_2000sims_15k/'
             '_covercress_agile_2026.11.6-8.38_2000sims_agile_1_full_evaluation.xlsx'
         )),
    dict(id='S7', acres=15_000, cc_days=200, cc_flow=1_911, mpsp=1.00,
         panel=200, source=(
             'analyses/results/cat_recovery/1911_200_2000_15k/'
             '_covercress_agile_2026.11.6-11.04_2000sims_agile_1_full_evaluation.xlsx'
         )),
    dict(id='S8', acres=3_000_000, cc_days=350, cc_flow=218_410, mpsp=-1.20,
         panel=350, source=None),
]

FLOW_COLUMN = ('covercress_feed', 'Cover cress feed flow rate [kg/hr]')
MPSP_COLUMN = ('Biorefinery', 'Minimum selling price (per L) [$/L]')
def read_monte_carlo(path: Path) -> pd.DataFrame:
    """Load raw sampled CC flow and MPSP values from a saved evaluation book."""
    raw = pd.read_excel(path, sheet_name='Raw data', header=[0, 1])
    missing = [column for column in (FLOW_COLUMN, MPSP_COLUMN) if column not in raw.columns]
    if missing:
        raise KeyError(f'{path}: missing expected raw-data columns {missing}')
    values = raw.loc[:, [FLOW_COLUMN, MPSP_COLUMN]].copy()
    values.columns = ['flow_kg_h', 'mpsp_usd_l']
    values = values.apply(pd.to_numeric, errors='coerce').dropna()
    return values


def add_scenario(ax, scenario: dict, box_width: float, summary_rows: list[dict]):
    """Show raw scenario MPSP samples as a boxplot at the nominal flow."""
    color = ACREAGE_COLORS[scenario['acres']]
    if scenario['source'] is None:
        summary_rows.append({
            'scenario': scenario['id'], 'source': 'supplied deterministic value',
            'n_samples': 0, 'median_mpsp': np.nan, 'p05': np.nan, 'p95': np.nan,
            'flow_p05': np.nan, 'flow_median': scenario['cc_flow'],
            'flow_p95': np.nan, 'supplied_mpsp': scenario['mpsp'],
        })
        return

    source_path = HERE / scenario['source']
    values = read_monte_carlo(source_path)
    # These are uncertainty samples, not a controlled feed-flow sweep. Place
    # each sample distribution at its scenario's nominal flow coordinate.
    all_quantiles = values['mpsp_usd_l'].quantile([0.05, 0.50, 0.95])
    q1, median, q3 = values['mpsp_usd_l'].quantile([0.25, 0.50, 0.75])
    ax.bxp(
        [{
            'label': '',
            'whislo': float(all_quantiles.loc[0.05]),
            'q1': float(q1),
            'med': float(median),
            'q3': float(q3),
            'whishi': float(all_quantiles.loc[0.95]),
            'fliers': [],
        }],
        positions=[scenario['cc_flow']], widths=box_width,
        showfliers=False, patch_artist=True, manage_ticks=False,
        boxprops={'facecolor': color, 'edgecolor': color, 'alpha': 0.55, 'linewidth': 1.2},
        medianprops={'color': _cabbi_hex(CABBI_colors.black.RGBn), 'linewidth': 1.4},
        whiskerprops={'color': color, 'linewidth': 1.2},
        capprops={'color': color, 'linewidth': 1.2},
    )
    ax.scatter(
        [scenario['cc_flow']], [float(median)], marker='D', s=26,
        facecolor='white', edgecolor=_cabbi_hex(CABBI_colors.black.RGBn),
        linewidth=0.9, zorder=6,
    )
    flow_quantiles = values['flow_kg_h'].quantile([0.05, 0.50, 0.95])
    summary_rows.append({
        'scenario': scenario['id'], 'source': str(source_path),
        'n_samples': len(values),
        'median_mpsp': float(all_quantiles.loc[0.50]),
        'p05': float(all_quantiles.loc[0.05]),
        'p95': float(all_quantiles.loc[0.95]),
        'flow_p05': float(flow_quantiles.loc[0.05]),
        'flow_median': float(flow_quantiles.loc[0.50]),
        'flow_p95': float(flow_quantiles.loc[0.95]),
        'supplied_mpsp': scenario['mpsp'],
    })


def plot_scenarios():
    operating_days = [60, 100, 200, 350]
    # Four compact panels in one row within the required 7-inch publication width.
    plt.rcParams.update({
        'font.family': 'Arial', 'font.size': 12,
        'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial',
        'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
    })
    fig, axes = plt.subplots(1, 4, figsize=(7.0, 4.7), sharey=True,
                             gridspec_kw={'wspace': 0.12})
    axes_by_panel = dict(zip(operating_days, axes))
    summary_rows: list[dict] = []

    panel_box_widths = {}
    for panel in operating_days:
        flows = [s['cc_flow'] for s in SCENARIOS if s['panel'] == panel]
        if len(flows) == 1:
            margin = flows[0] * 0.08
            xlo, xhi = flows[0] - margin, flows[0] + margin
        else:
            span = max(flows) - min(flows)
            margin_fraction = 0.25 if panel in (100, 200) else 0.08
            margin = span * margin_fraction
            xlo, xhi = min(flows) - margin, max(flows) + margin
        axes_by_panel[panel].set_xlim(xlo, xhi)
        panel_box_widths[panel] = 0.055 * (xhi - xlo)
    for scenario in SCENARIOS:
        add_scenario(axes_by_panel[scenario['panel']], scenario,
                     box_width=panel_box_widths[scenario['panel']],
                     summary_rows=summary_rows)

    for panel, ax in axes_by_panel.items():
        panel_title = {
            60: 'CC 60 d\nsoybean 200 d',
            100: 'CC 100 d\nsoybean 160 d',
            200: 'CC 200 d\nsoybean 60 d',
            350: 'CC 350 d\nsoybean 0 d',
        }[panel]
        ax.set_title(panel_title, fontsize=12, pad=5, linespacing=1.05)
        ax.grid(True, color=_cabbi_hex(CABBI_colors.grey.RGBn), linewidth=0.55, alpha=0.75)
        ax.set_axisbelow(True)
        ax.axhline(0, color=_cabbi_hex(CABBI_colors.black.RGBn), linewidth=0.7, alpha=0.75)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value / 1000:g}'))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.xaxis.set_minor_locator(AutoMinorLocator(5))
        ax.yaxis.set_minor_locator(AutoMinorLocator(5))
        ax.tick_params(axis='both', which='major', labelsize=12, direction='inout',
                       bottom=True, left=True, length=5)
        ax.tick_params(axis='both', which='minor', direction='inout',
                       bottom=True, left=True, length=3)
        ax.tick_params(axis='x', which='both', top=True, direction='in', length=4)
        ax.tick_params(axis='y', which='both', right=True, direction='in', length=4)
        for spine in ax.spines.values():
            spine.set_color(_cabbi_hex(CABBI_colors.black.RGBn))
            spine.set_linewidth(0.75)
        ax.set_xlabel('')
        ax.xaxis.get_offset_text().set_fontsize(12)
        panel_scenarios = [s for s in SCENARIOS if s['panel'] == panel]
        flows = [s['cc_flow'] for s in panel_scenarios]
    axes[0].set_ylabel(r'MPSP [\$·L$^{-1}$]', fontsize=12)
    fig.supxlabel(r'covercress feed flow [$10^3$ kg·h$^{-1}$]', fontsize=12, y=0.19)

    # Shared limits make scenario comparisons honest across acreage panels.
    axes[0].set_ylim(-3.8, 5.2)

    acreage_handles = [
        Line2D([0], [0], marker='o', linestyle='none', markersize=6,
               markerfacecolor=ACREAGE_COLORS[acres], markeredgecolor='white',
               label=f'{acres:,} acres')
        for acres in (6_000, 10_000, 15_000, 3_000_000)
    ]
    scenario_legend = fig.legend(
        handles=acreage_handles, loc='upper center', ncol=4,
        bbox_to_anchor=(0.5, 0.99), frameon=False,
        title='acreage scenario', title_fontsize=12, fontsize=12,
        columnspacing=0.9, handlelength=1.0, labelspacing=0.5,
    )
    fig.add_artist(scenario_legend)
    fig.text(0.5, 0.845, 'CC = CoverCress · paired schedule totals 260 operating days',
             ha='center', va='center', fontsize=12,
             color=_cabbi_hex(CABBI_colors.black.RGBn))
    key_handles = [
        Line2D([0], [0], color=_cabbi_hex(CABBI_colors.black.RGBn), linewidth=1.3,
               marker='D', markersize=5, markerfacecolor='white',
               markeredgecolor=_cabbi_hex(CABBI_colors.black.RGBn),
               label='box: 25th–75th percentiles; diamond: median; whiskers: 5th–95th'),
    ]
    fig.legend(handles=key_handles, loc='lower center', ncol=1,
               bbox_to_anchor=(0.5, 0.105), frameon=False, fontsize=12,
               columnspacing=1.0, handlelength=1.5)
    note = (
        'boxplots use raw Monte Carlo MPSP samples (2,000 per scenario, S1–S7); boxes show 25th–75th percentiles and whiskers show 5th–95th percentiles. '
        'paired scenarios use soybean days = 260 − CoverCress days; the 350-day scale-up uses soybean 0 days and is separate. '
        'the 3,000,000-acre case has no matching uncertainty file and is omitted from MPSP values.'
    )
    fig.text(0.5, 0.012, note, ha='center', va='bottom', fontsize=7.2,
             color=_cabbi_hex(CABBI_colors.black.RGBn), wrap=True)
    fig.subplots_adjust(left=0.12, right=0.99, top=0.70, bottom=0.32, wspace=0.12)

    png = RESULTS / 'covercress_scenario_mpsp_uncertainty.png'
    pdf = RESULTS / 'covercress_scenario_mpsp_uncertainty.pdf'
    fig.savefig(png, dpi=600, bbox_inches='tight', facecolor='white')
    fig.savefig(pdf, bbox_inches='tight', facecolor='white')
    summary_path = RESULTS / 'covercress_scenario_mpsp_uncertainty_summary.csv'
    pd.DataFrame(summary_rows).to_csv(summary_path, index=False)
    print(f'Saved {png}')
    print(f'Saved {pdf}')
    print(f'Saved {summary_path}')


if __name__ == '__main__':
    plot_scenarios()
