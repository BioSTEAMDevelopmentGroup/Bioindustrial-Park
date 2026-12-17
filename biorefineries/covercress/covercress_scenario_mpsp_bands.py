#!/usr/bin/env python3
"""Plot CoverCress MPSP vs operating days with 5th–95th percentile bands by acreage.

Uses the same scenario catalog and Monte Carlo readers as
``covercress_scenario_uncertainty_panels.py``. One axes shows median MPSP
lines with uncertainty bands for 10k and 15k acres, a single errorbar for
6k acres (60 d only), and an annotation that S8 (3M acres / 350 d) has no
matching uncertainty file.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator, MaxNLocator
import numpy as np
import pandas as pd
from biosteam.utils import CABBI_colors

from covercress_scenario_uncertainty_panels import (
    ACREAGE_COLORS,
    HERE,
    RESULTS,
    SCENARIOS,
    _cabbi_hex,
    read_monte_carlo,
)

RESULTS.mkdir(parents=True, exist_ok=True)

SUMMARY_FALLBACK = RESULTS / 'covercress_scenario_mpsp_uncertainty_summary.csv'


def _quantiles_from_source(scenario: dict) -> dict:
    """Return MPSP p05 / median / p95 for one scenario, or NaNs if no UA source."""
    row = {
        'scenario': scenario['id'],
        'acres': scenario['acres'],
        'cc_days': scenario['cc_days'],
        'cc_flow': scenario['cc_flow'],
        'n_samples': 0,
        'median_mpsp': np.nan,
        'p05': np.nan,
        'p95': np.nan,
        'source': None,
    }
    if scenario['source'] is None:
        row['source'] = 'no UA file'
        return row

    source_path = HERE / scenario['source']
    values = read_monte_carlo(source_path)
    q = values['mpsp_usd_l'].quantile([0.05, 0.50, 0.95])
    row.update({
        'n_samples': len(values),
        'median_mpsp': float(q.loc[0.50]),
        'p05': float(q.loc[0.05]),
        'p95': float(q.loc[0.95]),
        'source': str(source_path),
    })
    return row


def load_scenario_summary() -> pd.DataFrame:
    """Load MPSP quantiles from Excel Monte Carlo books, with CSV fallback."""
    rows: list[dict] = []
    try:
        for scenario in SCENARIOS:
            rows.append(_quantiles_from_source(scenario))
        return pd.DataFrame(rows)
    except Exception as exc:
        print(f'Excel Monte Carlo read failed ({exc}); trying summary CSV fallback.')

    if not SUMMARY_FALLBACK.is_file():
        raise RuntimeError(
            'Could not read Monte Carlo Excel files and no fallback summary CSV '
            f'at {SUMMARY_FALLBACK}'
        )

    cached = pd.read_csv(SUMMARY_FALLBACK)
    by_id = {s['id']: s for s in SCENARIOS}
    enriched = []
    for _, crow in cached.iterrows():
        sid = crow['scenario']
        meta = by_id[sid]
        enriched.append({
            'scenario': sid,
            'acres': meta['acres'],
            'cc_days': meta['cc_days'],
            'cc_flow': meta['cc_flow'],
            'n_samples': int(crow.get('n_samples', 0) or 0),
            'median_mpsp': float(crow['median_mpsp']) if pd.notna(crow.get('median_mpsp')) else np.nan,
            'p05': float(crow['p05']) if pd.notna(crow.get('p05')) else np.nan,
            'p95': float(crow['p95']) if pd.notna(crow.get('p95')) else np.nan,
            'source': crow.get('source', 'csv fallback'),
        })
    # Ensure S8 is present even if the cached CSV lacks percentiles.
    if 'S8' not in {r['scenario'] for r in enriched}:
        s8 = by_id['S8']
        enriched.append({
            'scenario': 'S8', 'acres': s8['acres'], 'cc_days': s8['cc_days'],
            'cc_flow': s8['cc_flow'], 'n_samples': 0,
            'median_mpsp': np.nan, 'p05': np.nan, 'p95': np.nan,
            'source': 'no UA file',
        })
    return pd.DataFrame(enriched)


def plot_mpsp_bands(summary: pd.DataFrame):
    """Draw one MPSP-vs-operating-days figure with acreage uncertainty bands."""
    plt.rcParams.update({
        'font.family': 'Arial', 'font.size': 12,
        'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial',
        'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
    })
    fig, ax = plt.subplots(figsize=(7.0, 4.6))

    black = _cabbi_hex(CABBI_colors.black.RGBn)
    grey = _cabbi_hex(CABBI_colors.grey.RGBn)

    # 10k and 15k: median lines + 5th–95th fill bands, sorted by operating days.
    for acres in (10_000, 15_000):
        subset = (
            summary.loc[summary['acres'] == acres]
            .dropna(subset=['median_mpsp'])
            .sort_values('cc_days')
        )
        if subset.empty:
            continue
        days = subset['cc_days'].to_numpy(dtype=float)
        med = subset['median_mpsp'].to_numpy(dtype=float)
        p05 = subset['p05'].to_numpy(dtype=float)
        p95 = subset['p95'].to_numpy(dtype=float)
        color = ACREAGE_COLORS[acres]
        ax.fill_between(days, p05, p95, color=color, alpha=0.25, linewidth=0, zorder=2)
        ax.plot(
            days, med, 'o-', color=color, markersize=6.0,
            markeredgecolor='white', markeredgewidth=0.7,
            linewidth=1.6, zorder=3, label=f'{acres:,} acres',
        )

    # 6k acres: single 60-day point with vertical 5th–95th errorbar.
    six_k = summary.loc[summary['acres'] == 6_000].dropna(subset=['median_mpsp'])
    if not six_k.empty:
        row = six_k.iloc[0]
        color = ACREAGE_COLORS[6_000]
        y = float(row['median_mpsp'])
        ax.errorbar(
            float(row['cc_days']), y,
            yerr=np.array([[y - float(row['p05'])], [float(row['p95']) - y]]),
            fmt='o', color=color, ecolor=color, elinewidth=1.8,
            capsize=4, markersize=6.0, markeredgecolor='white',
            markeredgewidth=0.7, zorder=4, label='6,000 acres',
        )

    # S8 (3M acres / 350 d): no UA — mark day on axis and annotate.
    ax.axvline(350, color=grey, linestyle=':', linewidth=0.9, alpha=0.85, zorder=1)
    ax.annotate(
        '3,000,000 acres / 350 d\nno matching UA file',
        xy=(350, 0.0), xytext=(305, 3.6),
        fontsize=9, color=black, ha='center', va='bottom',
        arrowprops=dict(arrowstyle='-', color=grey, lw=0.8),
    )

    ax.axhline(0, color=black, linewidth=0.7, alpha=0.75, zorder=1)
    ax.set_xlabel('operating days', fontsize=12)
    ax.set_ylabel(r'MPSP [\$·L$^{-1}$]', fontsize=12)
    ax.set_xticks([60, 100, 200, 350])
    ax.set_xlim(40, 370)
    ax.set_ylim(-4.0, 5.2)

    ax.grid(True, color=grey, linewidth=0.55, alpha=0.75)
    ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(axis='both', which='major', labelsize=12, direction='inout',
                   bottom=True, left=True, length=5)
    ax.tick_params(axis='both', which='minor', direction='inout',
                   bottom=True, left=True, length=3)
    ax.tick_params(axis='x', which='both', top=True, direction='in', length=4)
    ax.tick_params(axis='y', which='both', right=True, direction='in', length=4)
    for spine in ax.spines.values():
        spine.set_color(black)
        spine.set_linewidth(0.75)

    # Acreage legend plus explicit band key.
    acreage_handles = [
        Line2D([0], [0], marker='o', linestyle='none', markersize=6,
               markerfacecolor=ACREAGE_COLORS[6_000], markeredgecolor='white',
               label='6,000 acres (point ± 5th–95th)'),
        Line2D([0], [0], marker='o', color=ACREAGE_COLORS[10_000],
               linewidth=1.6, markersize=6, markeredgecolor='white',
               label='10,000 acres (median)'),
        Line2D([0], [0], marker='o', color=ACREAGE_COLORS[15_000],
               linewidth=1.6, markersize=6, markeredgecolor='white',
               label='15,000 acres (median)'),
        Patch(facecolor=ACREAGE_COLORS[10_000], edgecolor='none', alpha=0.25,
              label='5th–95th band (2,000 MC samples)'),
    ]
    ax.legend(handles=acreage_handles, loc='upper left', frameon=False,
              fontsize=10, handlelength=1.6, labelspacing=0.45)

    note = (
        'bands and points show raw Monte Carlo medians and 5th–95th percentiles '
        '(2,000 samples each, S1–S7). the 3,000,000-acre, 350-day case (S8) has '
        'no matching uncertainty file and is omitted from MPSP values.'
    )
    fig.text(0.5, 0.02, note, ha='center', va='bottom', fontsize=7.2,
             color=black, wrap=True)
    fig.subplots_adjust(left=0.12, right=0.98, top=0.96, bottom=0.22)

    png = RESULTS / 'covercress_scenario_mpsp_bands.png'
    pdf = RESULTS / 'covercress_scenario_mpsp_bands.pdf'
    fig.savefig(png, dpi=600, bbox_inches='tight', facecolor='white')
    fig.savefig(pdf, bbox_inches='tight', facecolor='white')
    print(f'Saved {png}')
    print(f'Saved {pdf}')
    return png, pdf


def main():
    summary = load_scenario_summary()
    summary_path = RESULTS / 'covercress_scenario_mpsp_bands_summary.csv'
    summary.to_csv(summary_path, index=False)
    print(f'Saved {summary_path}')

    # Quick verification print against known medians.
    for _, row in summary.iterrows():
        if pd.isna(row['median_mpsp']):
            print(f"{row['scenario']}: no UA")
        else:
            print(
                f"{row['scenario']} {int(row['acres']):,}ac/{int(row['cc_days'])}d: "
                f"{row['median_mpsp']:.2f} [{row['p05']:.2f}, {row['p95']:.2f}]"
            )

    plot_mpsp_bands(summary)


if __name__ == '__main__':
    main()
