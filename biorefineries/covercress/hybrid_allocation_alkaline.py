#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Publication plot for the covercress/soybean hybrid GWP allocation.

Accounting sequence: show positive inventory burdens, subtract inventory
credits, subtract the displaced-SPI market credit, then allocate the
remaining GWP across fuel products in proportion to lower heating value.
Requires system_agile_alkaline to have been simulated before import.
"""

from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from biorefineries.covercress.system_agile_alkaline import (
    get_agile_year_breakdown,
    get_allocation_CIs,
    agile_GWP_yr,
    ENERGY_PRODUCTS,
    SAF,
    GWP,
    agile,
    protein_isolate,
)

# Consistent, print-friendly style; Arial is used when installed.
mpl.rcParams.update({
    'font.family': 'Arial',
    'font.size': 10,
    'axes.labelsize': 11,
    'axes.titlesize': 12,
    'xtick.labelsize': 9,
    'ytick.labelsize': 9,
    'legend.fontsize': 8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

COLORS = {
    'CoverCress feedstock': '#2E7D32',
    'Soybean feedstock': '#00695C',
    'Hydrogen': '#4C78A8',
    'Citric acid': '#54A24B',
    'Pt/Al2O3': '#9C755F',
    'Hexane': '#ECA82C',
    'NaOH': '#B279A2',
    'NaCl': '#72B7B2',
    'NG (steam)': '#F58518',
    'NG (drying)': '#E45756',
    'Net electricity': '#79706E',
    'Direct non-biogenic': '#BAB0AC',
    'Other / balance': '#FF9DA6',
}

OUT = Path(__file__).resolve().parent / 'results'
OUT.mkdir(parents=True, exist_ok=True)

# Displaced-product credit: digestible protein delivered by the isolate,
# expressed as an equivalent mass of SPI, times the SPI market GWP factor.
PROTEIN_CONTENT_CC = 0.939
PROTEIN_DIGEST_CC = 0.89
SPI_CONTENT = 0.94
SPI_DIGEST = 0.95
RR = (PROTEIN_CONTENT_CC * PROTEIN_DIGEST_CC) / (SPI_CONTENT * SPI_DIGEST)
CI_SPI = float(protein_isolate.characterization_factors[GWP])

# Annualized agile flows are used consistently for mass, energy, and GWP.
annual_mass = {p: float(agile.flow_rates.get(p, 0.0)) for p in ENERGY_PRODUCTS}
annual_mass[protein_isolate] = float(agile.flow_rates.get(protein_isolate, 0.0))
m_saf = annual_mass[SAF]
m_protein = annual_mass[protein_isolate]
if m_saf <= 0:
    raise RuntimeError('Annual SAF flow is zero; run agile.simulate() before this plot.')

# Annual MJ from each fuel, using stream LHV (kJ/h) normalized to kg/h.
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

# Inventory category burdens from the LCA, in kg CO2e/year.
bd = get_agile_year_breakdown('GWP')  # kg CO2e/kg SAF
GWP_total = float(agile_GWP_yr())     # kg CO2e/year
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

# Reconcile only as an explicit, visible residual. Never rescale the measured
# category contributions to force closure (which would distort every category).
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
# By construction, burdens minus inventory credits equals the LCA total.
if not np.isclose(burdens_kg_yr - credits_kg_yr, GWP_total, rtol=1e-8, atol=1e-5):
    raise ArithmeticError('Inventory categories do not reconcile to agile_GWP_yr().')

protein_credit_kg_yr = m_protein * RR * CI_SPI
GWP_after_SPI_kg_yr = GWP_total - protein_credit_kg_yr
if GWP_total < 0:
    raise ValueError('Total inventory GWP is negative; review the LCA inventory.')

# Convert annual kg CO2e to g CO2e per MJ of annual SAF output.
def to_g_per_MJ(kg_yr):
    return kg_yr * 1000.0 / MJ_saf

burdens_g = to_g_per_MJ(burdens_kg_yr)
inventory_credits_g = to_g_per_MJ(credits_kg_yr)
electricity_credit_g = to_g_per_MJ(electricity_credit_kg_yr)
other_credits_g = to_g_per_MJ(other_credits_kg_yr)
GWP_total_g = to_g_per_MJ(GWP_total)
protein_credit_g = to_g_per_MJ(protein_credit_kg_yr)
GWP_after_SPI_g = to_g_per_MJ(GWP_after_SPI_kg_yr)
allocated_saf_g = to_g_per_MJ(GWP_after_SPI_kg_yr * f_saf)
allocated_other_g = to_g_per_MJ(GWP_after_SPI_kg_yr * f_other)

# Confirm the calculation agrees with the system's canonical hybrid metric.
ci = get_allocation_CIs()
canonical_hybrid_g = float(ci['hybrid']) * 1000.0 / (SAF.LHV / SAF.F_mass / 1000.0)
if not np.isclose(allocated_saf_g, canonical_hybrid_g, rtol=1e-6, atol=1e-5):
    raise ArithmeticError(
        f'Plot hybrid value ({allocated_saf_g:.6g}) differs from '
        f'get_allocation_CIs() ({canonical_hybrid_g:.6g}) g CO2e/MJ.'
    )

print(f'Protein replacement ratio (RR): {RR:.4f}')
print(f'SPI market GWP factor: {CI_SPI:.3f} kg CO2e/kg SPI')
print(f'Annual protein isolate: {m_protein:,.1f} kg/y')
print(f'SPI displacement credit: {protein_credit_kg_yr:,.1f} kg CO2e/y')
print(f'Fuel energy share: SAF {f_saf:.1%}; other fuels {f_other:.1%}')
print(f'Gross inventory burdens: {burdens_g:.2f} g CO2e/MJ SAF')
print(f'Electricity credit: {electricity_credit_g:.2f} g CO2e/MJ SAF')
print(f'Other inventory credits: {other_credits_g:.2f} g CO2e/MJ SAF')
print(f'After SPI credit: {GWP_after_SPI_g:.2f} g CO2e/MJ SAF')
print(f'Hybrid SAF result: {allocated_saf_g:.2f} g CO2e/MJ SAF')

# --- Positive-step waterfall ---
has_other_credits = other_credits_g > 1e-9
idx_gross = 0
idx_electricity = 1
idx_other_credit = 2 if has_other_credits else None
idx_net = 3 if has_other_credits else 2
idx_spi = idx_net + 1
idx_after_spi = idx_spi + 1
idx_saf = idx_after_spi + 1
idx_other_fuels = idx_saf + 1
x = np.arange(idx_other_fuels + 1)
fig, ax = plt.subplots(figsize=(11.8, 6.4), constrained_layout=True)
width = 0.66

# 1. Gross process burdens: every inventory burden is shown as a positive stack.
bottom = 0.0
legend_handles = []
for (name, _), value in zip(categories, category_kg_yr):
    if value <= 0:
        continue
    height = to_g_per_MJ(value)
    color = COLORS.get(name, COLORS['Other / balance'])
    ax.bar(idx_gross, height, width, bottom=bottom, color=color,
           edgecolor='white', linewidth=0.45)
    bottom += height
    legend_handles.append(Patch(facecolor=color, edgecolor='none', label=name))

# Credits are shown as positive magnitudes; net GWP already includes their subtraction.
electricity_color = '#1F77B4'
other_credit_color = '#9467BD'
spi_color = '#C44E52'
ax.bar(idx_electricity, electricity_credit_g, width, color=electricity_color,
       edgecolor='white', linewidth=0.5)
if has_other_credits:
    ax.bar(idx_other_credit, other_credits_g, width, color=other_credit_color,
           edgecolor='white', linewidth=0.5)

# Net GWP after all inventory credits, then the positive magnitude of displaced SPI.
ax.bar(idx_net, GWP_total_g, width, color='#6B7280', edgecolor='white', linewidth=0.5)
ax.bar(idx_spi, protein_credit_g, width, color=spi_color,
       edgecolor='white', linewidth=0.5)
ax.bar(idx_after_spi, GWP_after_SPI_g, width, color='#DD8452',
       edgecolor='white', linewidth=0.5)
ax.bar(idx_saf, allocated_saf_g, width, color='#3B7A57', edgecolor='white', linewidth=0.5)
ax.bar(idx_other_fuels, allocated_other_g, width, color='#17A2A4',
       edgecolor='white', linewidth=0.5)

legend_handles.append(Patch(facecolor=electricity_color, edgecolor='none',
                             label='Electricity credit (subtracted)'))
if has_other_credits:
    legend_handles.append(Patch(facecolor=other_credit_color, edgecolor='none',
                                label='Other inventory credits (subtracted)'))
legend_handles.append(Patch(facecolor=spi_color, edgecolor='none',
                             label='Displaced-SPI market credit (positive magnitude; subtracted)'))
ax.legend(handles=legend_handles, loc='upper left', bbox_to_anchor=(1.015, 1.0),
          frameon=False, title='Inventory contributions')

labels = [
    'Gross\ninventory\nburdens',
    'Electricity\ncredit',
]
if has_other_credits:
    labels.append('Other inventory\ncredits')
labels.extend([
    'Net GWP\nafter inventory',
    'Displaced-SPI\nmarket credit\n(positive magnitude)',
    'GWP after\nSPI credit',
    f'SAF allocation\n({f_saf:.1%} energy)',
    f'Other fuels\n({f_other:.1%} energy)',
])
ax.set_xticks(x, labels)
ax.set_ylabel(r'g CO$_2$e per MJ of SAF (lower heating value)')
ax.set_title('Hybrid GWP allocation for alkaline protein extraction', pad=12)
ax.axhline(0, color='#333333', linewidth=0.8)
ax.grid(axis='y', color='#D9D9D9', linewidth=0.65, alpha=0.75)
ax.set_axisbelow(True)
ax.set_xlim(-0.55, x[-1] + 0.55)

# Direct values and step labels make the subtraction sequence explicit.
def value_label(index, value, y=None, text=None):
    if y is None:
        y = value
    ax.annotate(text or f'{value:.1f}', (index, y), xytext=(0, 5),
                textcoords='offset points', ha='center', va='bottom',
                fontsize=9, fontweight='bold', color='#222222')

value_label(idx_gross, burdens_g)
value_label(idx_electricity, electricity_credit_g)
if has_other_credits:
    value_label(idx_other_credit, other_credits_g)
value_label(idx_net, GWP_total_g)
value_label(idx_spi, protein_credit_g)
value_label(idx_after_spi, GWP_after_SPI_g)
value_label(idx_saf, allocated_saf_g)
value_label(idx_other_fuels, allocated_other_g)

upper = max(burdens_g, electricity_credit_g, other_credits_g, GWP_total_g, protein_credit_g)
lower = min(0.0, GWP_after_SPI_g, allocated_saf_g, allocated_other_g)
ax.set_ylim(lower * 1.16 if lower < 0 else 0.0, max(1.0, upper * 1.16))

png = OUT / 'hybrid_allocation_alkaline.png'
pdf = OUT / 'hybrid_allocation_alkaline.pdf'
fig.savefig(png, dpi=600, bbox_inches='tight', facecolor='white')
fig.savefig(pdf, bbox_inches='tight', facecolor='white')
print('Saved PNG:', png)
print('Saved PDF:', pdf)
plt.show()
