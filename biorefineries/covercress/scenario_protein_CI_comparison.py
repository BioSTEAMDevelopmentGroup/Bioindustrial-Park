#!/usr/bin/env python3
"""Protein (co-product) carbon intensity across the six UA scenarios.

Per UA sample (Raw data sheet of each full_evaluation workbook):

    GWP_total [kg CO2e/yr] = Total CI [g/MJ] x SAF LHV [MJ/kg] x SAF [kg/yr] / 1000
    fuel credit [kg CO2e/yr] = sum(fuel [kg/yr] x fossil comparator [kg CO2e/kg])
    residual    [kg CO2e/yr] = GWP_total - fuel credit
    protein CI  [kg CO2e/kg] = residual / co-product [kg/yr]

Fossil comparators (CI x LHV): jet 3.84549, diesel 4.54768, naphtha 4.47670,
propane 3.77835 kg CO2e/kg. S1/S2 sell meal instead of protein isolate, so their
co-product CI is per kg meal.

CoverCress- vs soybean-season protein CI need per-season UA metrics
('CC protein CI' / 'Soy protein CI'). Standalone soy scenarios only have a
soybean season, so their soy protein CI equals the overall value.

Outputs (manuscript_figures/):
  scenario_protein_CI_overall.{png,pdf,svg}
  scenario_protein_CI_CC.{png,pdf,svg}      (only if per-season data exist)
  scenario_protein_CI_soy.{png,pdf,svg}
and analyses/results/scenario_comparison/ua_protein_CI_percentiles.xlsx
Boxes = 5th-95th percentile; white diamond = median.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from extract_UA_scenario_stats import SCENARIO_XLSX, COMPARISON_DIR
from scenario_MPSP_comparison import (
    CABBI_COLORS, FONT_PT, LABEL_PT, NOTE_PT, MAX_FIG_W_IN,
    SCENARIO_ORDER, SCENARIOS, SCENARIO_COLORS, LEGEND_LABELS,
    style_axis, _out_dir,
)

SAF_LHV_MJ_KG = 44.1285  # SAF.LHV / SAF.F_mass, identical in all six systems

FOSSIL_KG_PER_KG = {
    'SAF': 89.43 * 43.0 / 1000.0,
    'green_diesel': 105.76 * 43.0 / 1000.0,
    'naphtha': 100.60 * 44.5 / 1000.0,
    'propane': 81.43 * 46.4 / 1000.0,
}

COLUMN_HINTS = {
    'total_CI': 'total ci [g-co2-eq/mj]',
    'SAF': 'product yield [10^6 kg/yr]',
    'green_diesel': 'green diesel yield [10^6 kg/yr]',
    'naphtha': 'naphtha yield [10^6 kg/yr]',
    'propane': 'propane yield [10^6 kg/yr]',
    'protein': ('protein isolate yield [10^6 kg/yr]', 'meal yield [10^6 kg/yr]'),
    'CI_CC': 'cc protein ci [kg-co2-eq/kg]',
    'CI_soy': 'soy protein ci [kg-co2-eq/kg]',
}

STANDALONE_SOY = {'soy meal', 'soy alkaline', 'soy EAP'}

# Per-season CI columns only exist in newer agile UA runs; newest match wins.
RESULTS_DIR = COMPARISON_DIR.parent
SEASON_GLOBS = {
    'agile EAP': '_covercress_agile_2*_full_evaluation.xlsx',
    'agile alkaline': '_covercress_agile_alkaline_*_full_evaluation.xlsx',
    'agile meal': '_covercress_agile_meal_*_full_evaluation.xlsx',
}
PCTS = (5, 50, 95)
CI_XLABEL = r'protein CI [kg CO$_2$e$\cdot$kg$^{-1}$]'


def _find_col(feature_row, hint):
    hints = hint if isinstance(hint, tuple) else (hint,)
    for h in hints:
        for c, val in enumerate(feature_row):
            if isinstance(val, str) and val.strip().lower() == h:
                return c
    return None


def read_samples(path):
    raw = pd.read_excel(path, sheet_name='Raw data', header=None)
    features = raw.iloc[1].tolist()
    cols = {k: _find_col(features, h) for k, h in COLUMN_HINTS.items()}
    missing = [k for k in ('total_CI', 'SAF', 'green_diesel', 'naphtha', 'propane', 'protein')
               if cols[k] is None]
    if missing:
        raise KeyError(f'{path.name}: missing columns {missing}')
    data = raw.iloc[3:]
    get = lambda k: pd.to_numeric(data.iloc[:, cols[k]], errors='coerce').to_numpy(float)

    m = {k: get(k) * 1e6 for k in ('SAF', 'green_diesel', 'naphtha', 'propane', 'protein')}
    GWP_total = get('total_CI') * SAF_LHV_MJ_KG * m['SAF'] / 1000.0
    credit = sum(m[k] * FOSSIL_KG_PER_KG[k] for k in FOSSIL_KG_PER_KG)
    residual = GWP_total - credit
    out = pd.DataFrame({
        'GWP_total_kg_yr': GWP_total,
        'fuel_credit_kg_yr': credit,
        'residual_kg_yr': residual,
        'protein_kg_yr': m['protein'],
        'CI_overall': residual / m['protein'],
    })
    out['CI_CC'] = get('CI_CC') if cols['CI_CC'] is not None else np.nan
    out['CI_soy'] = get('CI_soy') if cols['CI_soy'] is not None else np.nan
    return out.dropna(subset=['CI_overall'])


def find_season_workbook(name):
    """Newest agile workbook (results/ or scenario_comparison/) with per-season CI columns."""
    candidates = [p for d in (RESULTS_DIR, COMPARISON_DIR) for p in d.glob(SEASON_GLOBS[name])]
    for path in sorted(candidates, key=lambda p: p.stat().st_mtime, reverse=True):
        features = pd.read_excel(path, sheet_name='Raw data', header=None, nrows=2).iloc[1].tolist()
        if _find_col(features, COLUMN_HINTS['CI_CC']) is not None:
            return path
    return None


def pct(series):
    s = series.dropna().to_numpy(float)
    if not s.size:
        return {'p5': np.nan, 'med': np.nan, 'p95': np.nan, 'n': 0}
    p5, med, p95 = np.percentile(s, PCTS)
    return {'p5': p5, 'med': med, 'p95': p95, 'n': s.size}


def collect():
    rows, stats = [], {'overall': {}, 'CC': {}, 'soy': {}}
    for name in SCENARIO_ORDER:
        df = read_samples(Path(SCENARIO_XLSX[name]))
        stats['overall'][name] = pct(df['CI_overall'])
        season_file = ''
        if name in STANDALONE_SOY:
            stats['CC'][name] = pct(pd.Series(dtype=float))
            stats['soy'][name] = stats['overall'][name]
        else:
            season = df
            if df['CI_CC'].isna().all():
                path = find_season_workbook(name)
                season = read_samples(path) if path is not None else df
                season_file = path.name if path is not None else ''
                print(f'{name}: per-season CI from {season_file or "(none found)"}')
            stats['CC'][name] = pct(season['CI_CC'])
            stats['soy'][name] = pct(season['CI_soy'])
        row = {'scenario': name, 'n': len(df), 'season_source_file': season_file,
               'n_season': stats['soy'][name]['n'],
               'GWP_total_med_kg_yr': df['GWP_total_kg_yr'].median(),
               'fuel_credit_med_kg_yr': df['fuel_credit_kg_yr'].median(),
               'residual_med_kg_yr': df['residual_kg_yr'].median(),
               'protein_med_kg_yr': df['protein_kg_yr'].median()}
        for basis in ('overall', 'CC', 'soy'):
            for k in ('p5', 'med', 'p95'):
                row[f'CI_{basis}_{k}'] = stats[basis][name][k]
        rows.append(row)
    return pd.DataFrame(rows), stats


def plot(stats_basis, stem, title_note, n):
    plt.rcParams.update({
        'font.family': 'Arial', 'font.size': FONT_PT, 'axes.unicode_minus': False,
        'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial',
        'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
        'pdf.fonttype': 42, 'ps.fonttype': 42,
    })
    fig, ax = plt.subplots(figsize=(MAX_FIG_W_IN, 5.0))
    y_positions = list(range(len(SCENARIOS) - 1, -1, -1))
    for name, y, color in zip(SCENARIO_ORDER, y_positions, SCENARIO_COLORS):
        s = stats_basis[name]
        if not s['n']:
            ax.text(0.5, y, 'n/a (no CoverCress season)', va='center', ha='center',
                    transform=ax.get_yaxis_transform(),
                    fontsize=NOTE_PT + 1, color=CABBI_COLORS['black'], style='italic')
            continue
        ax.barh(y, s['p95'] - s['p5'], left=s['p5'], height=0.42, color=color,
                alpha=0.85, edgecolor=CABBI_COLORS['black'], linewidth=0.8, zorder=3)
        ax.scatter(s['med'], y, marker='D', s=36, facecolor='white',
                   edgecolor=CABBI_COLORS['black'], linewidth=0.9, zorder=6)
    ax.axvline(0, color=CABBI_COLORS['black'], linewidth=0.9, zorder=1)
    ax.set_yticks(y_positions, SCENARIOS)
    ax.set_ylim(-0.55, len(SCENARIOS) - 0.45)
    finite = [v for s in stats_basis.values() for v in (s['p5'], s['p95']) if np.isfinite(v)]
    lo, hi = min(finite + [0.0]), max(finite + [0.0])
    pad = 0.06 * (hi - lo) if hi > lo else 1.0
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_xlabel(CI_XLABEL, fontsize=LABEL_PT, fontweight='bold')
    ax.set_ylabel('scenario', fontsize=LABEL_PT, fontweight='bold')
    style_axis(ax)

    fig.legend(
        handles=[Patch(facecolor=c, edgecolor=CABBI_COLORS['black'], label=l)
                 for c, l in zip(SCENARIO_COLORS, LEGEND_LABELS)],
        loc='lower center', ncol=2, frameon=False, bbox_to_anchor=(0.52, 0.90),
        fontsize=FONT_PT - 1, handlelength=1.2, columnspacing=1.0, handletextpad=0.5,
    )
    fig.text(
        0.52, -0.04,
        f'{title_note}; residual GWP after fossil fuel displacement (jet, diesel, naphtha, LPG); '
        f'S1/S2 per kg meal.\nnote: boxes = 5th–95th; diamond = median; {n}.',
        ha='center', va='bottom', fontsize=NOTE_PT, color=CABBI_COLORS['black'],
    )
    fig.subplots_adjust(left=0.10, right=0.98, top=0.78, bottom=0.18)
    out = _out_dir()
    out.mkdir(parents=True, exist_ok=True)
    for ext in ('png', 'pdf', 'svg'):
        kw = dict(bbox_inches='tight', facecolor='white')
        if ext == 'png':
            kw['dpi'] = 300
        fig.savefig(out / f'{stem}.{ext}', **kw)
    plt.close(fig)
    print(f'wrote {out / stem}.png/.pdf/.svg')


def main():
    table, stats = collect()
    xlsx = COMPARISON_DIR / 'ua_protein_CI_percentiles.xlsx'
    table.to_excel(xlsx, index=False)
    print(f'wrote {xlsx}')
    def n_note(basis):
        ns = {code: stats[basis][name]['n'] for code, name in zip(SCENARIOS, SCENARIO_ORDER)
              if stats[basis][name]['n']}
        if len(set(ns.values())) == 1:
            return f'N={next(iter(ns.values()))} UA samples per scenario'
        return 'UA samples: ' + ', '.join(f'{c} N={v}' for c, v in ns.items())

    plot(stats['overall'], 'scenario_protein_CI_overall',
         'Overall protein CI (full year, mass allocation)', n_note('overall'))
    plot(stats['soy'], 'scenario_protein_CI_soy', 'Soybean-season protein CI', n_note('soy'))
    if any(stats['CC'][s]['n'] for s in SCENARIO_ORDER):
        plot(stats['CC'], 'scenario_protein_CI_CC', 'CoverCress-season protein CI', n_note('CC'))
    else:
        print('No per-season CI columns in agile workbooks; CC plot skipped.')

    print(f'\n{"":4s}{"scenario":16s} {"overall p5/med/p95":>28s} {"CC med":>9s} {"soy med":>9s}  [kg CO2e/kg]')
    for code, name in zip(SCENARIOS, SCENARIO_ORDER):
        o, c, s = stats['overall'][name], stats['CC'][name], stats['soy'][name]
        print(f'{code:4s}{name:16s} {o["p5"]:8.3f} / {o["med"]:8.3f} / {o["p95"]:8.3f} '
              f'{c["med"]:9.3f} {s["med"]:9.3f}')


if __name__ == '__main__':
    main()
