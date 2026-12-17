#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publication plot for the CoverCress/soybean hybrid GWP allocation.

Accounting sequence: show positive inventory burdens, subtract inventory
credits, subtract the displaced-SPI market credit (full agile-year protein
isolate — matches system_agile.get_allocation_CIs), then allocate the remaining
GWP across fuel products in proportion to lower heating value.
Requires system_agile to have been simulated before import.

Figure styling follows Guest Group / CABBI design guidelines.
"""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.ticker import AutoMinorLocator

from biorefineries.covercress.system_agile import (
    ENERGY_PRODUCTS,
    GWP,
    SAF,
    agile,
    agile_GWP_yr,
    get_agile_year_breakdown,
    get_allocation_CIs,
    protein_isolate,
)

# ---------------------------------------------------------------------------
# Guest / CABBI figure style
# ---------------------------------------------------------------------------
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

FONT_PT = 11   # one pt below preferred 12 — needed for 7 in waterfall readability
LABEL_PT = 13  # one pt below preferred 14
NOTE_PT = 8
MAX_FIG_W_IN = 7.0
MAX_FIG_H_IN = 10.0

YLABEL = (
    r'GWP [$\mathrm{g\,CO}_{2}\mathrm{e}\!\cdot\!\mathrm{MJ}^{-1}$ SAF]'
)

# Category → CABBI palette (each stack segment unique; no reuse with step bars)
CATEGORY_COLORS = {
    'CoverCress feedstock': CABBI_COLORS['green'],       # #007f3d
    'Soybean feedstock': CABBI_COLORS['teal_green'],     # #1a8476
    'Hydrogen': CABBI_COLORS['blue'],                    # #82cfd0
    'Citric acid': CABBI_COLORS['green_soft'],           # #3ba459
    'Pt/Al2O3': CABBI_COLORS['brown'],                   # #98876e  (stack only)
    'Hexane': CABBI_COLORS['yellow'],                    # #ffdd50
    'NaOH': CABBI_COLORS['blue_light'],                  # #b2e0e5
    'Enzyme': CABBI_COLORS['teal'],                      # #00a996
    'NG (steam)': CABBI_COLORS['orange'],                # #fcb813
    'NG (drying)': '#d4890a',                            # darker orange
    'Net electricity': '#c4bfb8',                        # unused when credit
    'Direct non-biogenic': CABBI_COLORS['grey'],         # #e1deda  (top grey band)
    'Other / balance': '#b8a890',
}

# Step bars: distinct from stack (esp. net ≠ Pt brown)
STEP_COLORS = {
    'electricity_credit': CABBI_COLORS['blue_light'],
    'net': CABBI_COLORS['black'],          # was brown — collided with Pt/Al2O3
    'spi': CABBI_COLORS['orange'],
    'after_spi': CABBI_COLORS['green_dirty'],
    'saf': '#0d5c2e',                      # darker green than CoverCress stack
    'other_fuels': '#0e6b5c',              # darker teal than Soybean stack
}

mpl.rcParams.update({
    'font.family': 'Arial',
    'font.size': FONT_PT,
    'axes.labelsize': LABEL_PT,
    'axes.titlesize': LABEL_PT,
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

OUT = Path(__file__).resolve().parent / 'results'
OUT.mkdir(parents=True, exist_ok=True)


def style_axis(ax):
    """Primary ticks inout; mirrored top/right ticks inward only."""
    ax.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax.tick_params(
        axis='x', which='major', direction='inout', length=7, width=1.0,
        labelsize=FONT_PT,
    )
    ax.tick_params(axis='x', which='minor', direction='inout', length=4, width=0.8)
    ax.tick_params(
        axis='y', which='major', direction='inout', length=7, width=1.0,
        labelsize=FONT_PT,
    )
    ax.tick_params(axis='y', which='minor', direction='inout', length=4, width=0.8)

    sec_x = ax.secondary_xaxis('top')
    sec_y = ax.secondary_yaxis('right')
    sec_y.yaxis.set_major_locator(ax.yaxis.get_major_locator())
    sec_y.yaxis.set_minor_locator(ax.yaxis.get_minor_locator())
    sec_x.tick_params(
        axis='x', which='major', direction='in', length=7, width=1.0, labeltop=False,
    )
    sec_x.tick_params(
        axis='x', which='minor', direction='in', length=4, width=0.8, labeltop=False,
    )
    sec_y.tick_params(
        axis='y', which='major', direction='in', length=7, width=1.0, labelright=False,
    )
    sec_y.tick_params(
        axis='y', which='minor', direction='in', length=4, width=0.8, labelright=False,
    )

    ax.grid(axis='y', color=CABBI_COLORS['grey'], linewidth=0.8)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color(CABBI_COLORS['black'])
        spine.set_linewidth(1.0)


# ---------------------------------------------------------------------------
# Accounting (full agile-year protein SPI credit)
# ---------------------------------------------------------------------------
PROTEIN_CONTENT_CC = 0.939
PROTEIN_DIGEST_CC = 0.89
SPI_CONTENT = 0.94
SPI_DIGEST = 0.95
RR = (PROTEIN_CONTENT_CC * PROTEIN_DIGEST_CC) / (SPI_CONTENT * SPI_DIGEST)
CI_SPI = float(protein_isolate.characterization_factors[GWP])

annual_mass = {p: float(agile.flow_rates.get(p, 0.0)) for p in ENERGY_PRODUCTS}
m_saf = annual_mass[SAF]
# Full agile-year protein isolate (CoverCress + soybean seasons)
m_protein = float(agile.flow_rates.get(protein_isolate, 0.0))
if m_saf <= 0:
    raise RuntimeError('Annual SAF flow is zero; run agile.simulate() before this plot.')


def annual_MJ(stream):
    if stream.F_mass <= 0:
        return 0.0
    return annual_mass[stream] * (stream.LHV / stream.F_mass) / 1000.0


energy_MJ = {p: annual_MJ(p) for p in ENERGY_PRODUCTS}
energy_total = sum(energy_MJ.values())
MJ_saf = energy_MJ[SAF]
if energy_total <= 0 or MJ_saf <= 0:
    raise RuntimeError('Fuel energy flow is zero; cannot perform energy allocation.')
f_saf = energy_MJ[SAF] / energy_total
f_other = 1.0 - f_saf

bd = get_agile_year_breakdown('GWP')
GWP_total = float(agile_GWP_yr())
categories = [
    ('CoverCress feedstock', bd['covercress feedstock*']),
    ('Soybean feedstock', bd['soybean feedstock']),
    ('Hydrogen', bd['hydrogen']),
    ('Citric acid', bd['citric acid']),
    ('Pt/Al2O3', bd['platinum on alumina']),
    ('Hexane', bd['hexane']),
    ('NaOH', bd['NaOH']),
    ('Enzyme', bd['enzyme']),
    ('NG (steam)', bd['natural gas\n(for steam generation)']),
    ('NG (drying)', bd['natural gas\n(product drying)']),
    ('Net electricity', bd['net electricity']),
    ('Direct non-biogenic', bd['direct non-biogenic\nemissions']),
]
category_names = [name for name, _ in categories]
category_kg_yr = np.array([value * m_saf for _, value in categories], dtype=float)

balance_kg_yr = GWP_total - float(category_kg_yr.sum())
if abs(balance_kg_yr) > max(1e-6, 1e-6 * abs(GWP_total)):
    categories.append(('Other / balance', balance_kg_yr / m_saf))
    category_names.append('Other / balance')
    category_kg_yr = np.append(category_kg_yr, balance_kg_yr)

burdens_kg_yr = float(np.clip(category_kg_yr, 0.0, None).sum())
credits_kg_yr = float(-np.clip(category_kg_yr, None, 0.0).sum())
electricity_index = category_names.index('Net electricity')
electricity_credit_kg_yr = max(0.0, -float(category_kg_yr[electricity_index]))
other_credits_kg_yr = credits_kg_yr - electricity_credit_kg_yr
if not np.isclose(burdens_kg_yr - credits_kg_yr, GWP_total, rtol=1e-8, atol=1e-5):
    raise ArithmeticError('Inventory categories do not reconcile to agile_GWP_yr().')

protein_credit_kg_yr = m_protein * RR * CI_SPI
GWP_after_SPI_kg_yr = GWP_total - protein_credit_kg_yr
if GWP_total < 0:
    raise ValueError('Total inventory GWP is negative; review the LCA inventory.')


def to_g_per_MJ(kg_yr):
    return kg_yr * 1000.0 / MJ_saf


burdens_g = to_g_per_MJ(burdens_kg_yr)
electricity_credit_g = to_g_per_MJ(electricity_credit_kg_yr)
other_credits_g = to_g_per_MJ(other_credits_kg_yr)  # kept in net GWP; not plotted
GWP_total_g = to_g_per_MJ(GWP_total)
protein_credit_g = to_g_per_MJ(protein_credit_kg_yr)
GWP_after_SPI_g = to_g_per_MJ(GWP_after_SPI_kg_yr)
allocated_saf_g = to_g_per_MJ(GWP_after_SPI_kg_yr * f_saf)
allocated_other_g = to_g_per_MJ(GWP_after_SPI_kg_yr * f_other)

ci = get_allocation_CIs()
canonical_hybrid_g = float(ci['hybrid']) * 1000.0 / (SAF.LHV / SAF.F_mass / 1000.0)
if not np.isclose(allocated_saf_g, canonical_hybrid_g, rtol=1e-6, atol=1e-5):
    raise ArithmeticError(
        f'Plot hybrid value ({allocated_saf_g:.6g}) differs from '
        f'get_allocation_CIs() ({canonical_hybrid_g:.6g}) g CO2e/MJ.'
    )

print(f'Protein replacement ratio (RR): {RR:.4f}')
print(f'SPI market GWP factor: {CI_SPI:.3f} kg CO2e/kg SPI')
print(f'Annual protein isolate (agile year): {m_protein:,.1f} kg/y')
print(f'SPI displacement credit: {protein_credit_kg_yr:,.1f} kg CO2e/y')
print(f'Fuel energy share: SAF {f_saf:.1%}; other fuels {f_other:.1%}')
print(f'Gross inventory burdens: {burdens_g:.2f} g CO2e/MJ SAF')
print(f'Electricity credit: {electricity_credit_g:.2f} g CO2e/MJ SAF')
print(f'(Residual inventory credits not plotted: {other_credits_g:.2f} g CO2e/MJ SAF)')
print(f'After SPI credit: {GWP_after_SPI_g:.2f} g CO2e/MJ SAF')
print(f'Hybrid SAF result: {allocated_saf_g:.2f} g CO2e/MJ SAF')

# ---------------------------------------------------------------------------
# Waterfall figure (electricity credit only; no "other credits" bar)
# ---------------------------------------------------------------------------
idx_gross = 0
idx_elec = 1
idx_net = 2
idx_spi = 3
idx_after_spi = 4
idx_saf = 5
idx_other_fuels = 6
x = np.arange(idx_other_fuels + 1)

fig_w = min(MAX_FIG_W_IN, 7.0)
fig_h = min(MAX_FIG_H_IN, 5.6)
fig, ax = plt.subplots(figsize=(fig_w, fig_h))
width = 0.62

# Stacked gross burdens — legend lists every positive inventory slice
bottom = 0.0
stack_handles = []
stack_contrib = []  # (name, g/MJ) for note / debug
for (name, _), value in zip(categories, category_kg_yr):
    if value <= 0:
        continue
    height = to_g_per_MJ(value)
    color = CATEGORY_COLORS.get(name, CABBI_COLORS['brown'])
    ax.bar(
        idx_gross, height, width, bottom=bottom, color=color,
        edgecolor=CABBI_COLORS['black'], linewidth=0.35, zorder=2,
    )
    bottom += height
    stack_contrib.append((name, height))
    stack_handles.append(Patch(
        facecolor=color, edgecolor=CABBI_COLORS['black'],
        linewidth=0.4, label=f'{name} ({height:.1f})',
    ))

ax.bar(
    idx_elec, electricity_credit_g, width,
    color=STEP_COLORS['electricity_credit'],
    edgecolor=CABBI_COLORS['black'], linewidth=0.6, hatch='///', zorder=2,
)
ax.bar(idx_net, GWP_total_g, width, color=STEP_COLORS['net'],
       edgecolor=CABBI_COLORS['black'], linewidth=0.5, zorder=2)
ax.bar(idx_spi, protein_credit_g, width, color=STEP_COLORS['spi'],
       edgecolor=CABBI_COLORS['black'], linewidth=0.6, hatch='xxx', zorder=2)
ax.bar(idx_after_spi, GWP_after_SPI_g, width, color=STEP_COLORS['after_spi'],
       edgecolor=CABBI_COLORS['black'], linewidth=0.5, zorder=2)
ax.bar(idx_saf, allocated_saf_g, width, color=STEP_COLORS['saf'],
       edgecolor=CABBI_COLORS['black'], linewidth=0.5, zorder=2)
ax.bar(idx_other_fuels, allocated_other_g, width, color=STEP_COLORS['other_fuels'],
       edgecolor=CABBI_COLORS['black'], linewidth=0.5, zorder=2)

credit_handles = [
    Patch(
        facecolor=STEP_COLORS['electricity_credit'], edgecolor=CABBI_COLORS['black'],
        linewidth=0.4, hatch='///', label='electricity credit (subtracted)',
    ),
    Patch(
        facecolor=STEP_COLORS['spi'], edgecolor=CABBI_COLORS['black'],
        linewidth=0.4, hatch='xxx', label='displaced-SPI (agile protein)',
    ),
    Patch(
        facecolor=STEP_COLORS['net'], edgecolor=CABBI_COLORS['black'],
        linewidth=0.4, label='net GWP (after inventory credits)',
    ),
]
legend_handles = stack_handles + credit_handles

print('Gross burden slices [g CO2e/MJ SAF]:')
for name, height in stack_contrib:
    print(f'  {name:28s}  {height:7.2f}')

tick_labels = [
    'gross\nburdens',
    'electricity\ncredit',
    'net GWP',
    'SPI credit\n(agile protein)',
    'after SPI',
    f'SAF\n({f_saf:.0%})',
    f'other fuels\n({f_other:.0%})',
]
ax.set_xticks(x)
ax.set_xticklabels(tick_labels, fontsize=FONT_PT, ha='center')
ax.set_ylabel(YLABEL, fontsize=LABEL_PT, labelpad=4)
ax.set_title(
    'hybrid GWP allocation: agile-protein SPI credit, then fuel-energy allocation',
    fontsize=12, pad=8,
)
ax.axhline(0, color=CABBI_COLORS['black'], linewidth=0.9, zorder=1)
ax.set_xlim(-0.55, x[-1] + 0.55)

upper = max(burdens_g, electricity_credit_g, GWP_total_g, protein_credit_g)
lower = min(0.0, GWP_after_SPI_g, allocated_saf_g, allocated_other_g)
ax.set_ylim(lower * 1.16 if lower < 0 else 0.0, max(1.0, upper * 1.22))


def value_label(index, value):
    ax.annotate(
        f'{value:.1f}', (index, value), xytext=(0, 4),
        textcoords='offset points', ha='center', va='bottom',
        fontsize=FONT_PT, color=CABBI_COLORS['black'],
    )


value_label(idx_gross, burdens_g)
value_label(idx_elec, electricity_credit_g)
value_label(idx_net, GWP_total_g)
value_label(idx_spi, protein_credit_g)
value_label(idx_after_spi, GWP_after_SPI_g)
value_label(idx_saf, allocated_saf_g)
value_label(idx_other_fuels, allocated_other_g)

style_axis(ax)

# Legend above plot — 4 columns so feedstock + direct non-biogenic stay visible
fig.legend(
    handles=legend_handles,
    loc='lower center',
    bbox_to_anchor=(0.52, 0.82),
    ncol=4,
    frameon=False,
    fontsize=NOTE_PT + 1,  # fit all stack colors; still ≥9 pt
    title='gross inventory (value in legend) · hatched = credits · black = net GWP',
    title_fontsize=NOTE_PT + 1,
    handlelength=1.0,
    columnspacing=0.7,
    handletextpad=0.35,
    labelspacing=0.25,
)

feed_bits = [
    f'{n}={h:.1f}' for n, h in stack_contrib
    if 'feedstock' in n.lower() or 'non-biogenic' in n.lower()
]
feed_note = ('; '.join(feed_bits) + '. ') if feed_bits else ''

# Bottom note (internal reference; <10 pt)
note = (
    rf'note: {feed_note}'
    rf'top grey stack = direct non-biogenic. '
    rf'Pt/Al$_2$O$_3$ = brown; net GWP = black (not the same). '
    rf'electricity credit plotted separately; residual inventory credits '
    rf'(~{other_credits_g:.1f} g CO$_2$e·MJ$^{{-1}}$) remain inside net GWP. '
    rf'SPI credit = CoverCress-season protein only '
    rf'(RR={RR:.3f} × {CI_SPI:.1f} kg CO$_2$e·kg$^{{-1}}$ SPI). '
    rf'SAF share = {f_saf:.1%} of fuel MJ.'
)
fig.text(
    0.52, 0.012, note, ha='center', va='bottom',
    fontsize=NOTE_PT, color=CABBI_COLORS['black'], wrap=True,
)

fig.subplots_adjust(left=0.12, right=0.98, top=0.72, bottom=0.20)

png = OUT / 'hybrid_allocation_publication.png'
pdf = OUT / 'hybrid_allocation_publication.pdf'
fig.savefig(png, dpi=600, facecolor='white')
fig.savefig(pdf, facecolor='white')
print('Saved PNG:', png)
print('Saved PDF:', pdf)
plt.show()
