#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compare protein-isolate displacement with meal sale without expansion.

The enzyme-assisted and alkaline cases subtract the displaced-SPI market
credit. The meal case subtracts the meal GWP credit (meal flow times the soybean-seed
GWP factor, 0.27 kg CO2e/kg meal) from total process GWP, then allocates the
remainder among fuel products by lower heating value.
"""

from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from biorefineries.covercress import system_agile as enzyme_system
from biorefineries.covercress import system_agile_alkaline as alkaline_system
from biorefineries.covercress import system_agile_meal as meal_system

mpl.rcParams.update({
    'font.family': 'Arial',
    'font.size': 12,
    'axes.labelsize': 16,
    'axes.titlesize': 16,
    'xtick.labelsize': 11,
    'ytick.labelsize': 12,
    'legend.fontsize': 16,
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
    'Enzyme': '#72B7B2',
    'NG (steam)': '#F58518',
    'NG (drying)': '#E45756',
    'Net electricity': '#79706E',
    'Direct non-biogenic': '#BAB0AC',
    'Other / balance': '#FF9DA6',
    'Electricity credit': '#1F77B4',
    'Other inventory credits': '#9467BD',
    'Byproduct credit': '#C44E52',
    'Net inventory GWP': '#6B7280',
    'GWP after coproduct credit': '#DD8452',
    'SAF allocation': '#3B7A57',
    'Other fuels allocation': '#17A2A4',
}

CATEGORY_KEYS = [
    ('CoverCress feedstock', 'covercress feedstock*'),
    ('Soybean feedstock', 'soybean feedstock'),
    ('Hydrogen', 'hydrogen'),
    ('Citric acid', 'citric acid'),
    ('Pt/Al2O3', 'platinum on alumina'),
    ('Hexane', 'hexane'),
    ('NaOH', 'NaOH'),
    ('Enzyme', 'enzyme'),
    ('NG (steam)', 'natural gas\n(for steam generation)'),
    ('NG (drying)', 'natural gas\n(product drying)'),
    ('Net electricity', 'net electricity'),
    ('Direct non-biogenic', 'direct non-biogenic\nemissions'),
]
RR = (0.939 * 0.89) / (0.94 * 0.95)


def prepare_case(module, name, credit_type):
    """Build annual inventory and fuel-energy allocation for one agile system."""
    streams = module.ENERGY_PRODUCTS
    SAF = module.SAF
    mass = {p: float(module.agile.flow_rates.get(p, 0.0)) for p in streams}
    m_saf = mass[SAF]
    if m_saf <= 0:
        raise RuntimeError(f'{name}: annual SAF flow is zero.')

    def annual_MJ(stream):
        if stream.F_mass <= 0:
            return 0.0
        return mass[stream] * (stream.LHV / stream.F_mass) / 1000.0

    fuel_energy = {p: annual_MJ(p) for p in streams}
    total_energy = sum(fuel_energy.values())
    saf_energy = fuel_energy[SAF]
    if total_energy <= 0 or saf_energy <= 0:
        raise RuntimeError(f'{name}: fuel energy flow is zero.')
    f_saf = saf_energy / total_energy

    breakdown = module.get_agile_year_breakdown('GWP')
    total = float(module.agile_GWP_yr())
    rows = [(label, float(breakdown[key]) * m_saf) for label, key in CATEGORY_KEYS]
    residual = total - sum(value for _, value in rows)
    if abs(residual) > max(1e-6, 1e-6 * abs(total)):
        rows.append(('Other / balance', residual))

    burdens = sum(max(value, 0.0) for _, value in rows)
    inventory_credits = sum(max(-value, 0.0) for _, value in rows)
    net_electricity = next(value for label, value in rows if label == 'Net electricity')
    electricity_credit = max(-net_electricity, 0.0)
    other_credits = inventory_credits - electricity_credit
    if not np.isclose(burdens - inventory_credits, total, rtol=1e-8, atol=1e-5):
        raise ArithmeticError(f'{name}: inventory categories do not reconcile to agile_GWP_yr().')

    if credit_type == 'spi':
        protein = module.protein_isolate
        m_protein = float(module.agile.flow_rates.get(protein, 0.0))
        cf_coproduct = float(protein.characterization_factors[module.GWP])
        coproduct_credit = m_protein * RR * cf_coproduct
        coproduct_name = 'Displaced-SPI market credit'
        canonical = float(module.get_allocation_CIs()['hybrid'])
        case_note = 'SPI displacement'
    elif credit_type == 'meal_soybean_seed':
        # Subtract meal GWP credit: meal output × soybean-seed reference CF.
        meal = module.meal
        m_meal = float(module.agile.flow_rates.get(meal, 0.0))
        meal_gwp_cf = float(module.CFs['GWP_100']['Soybean'])
        coproduct_credit = m_meal * meal_gwp_cf
        coproduct_name = 'Meal GWP credit'
        canonical = float(module.get_allocation_CIs()['hybrid'])
        case_note = 'soybean-seed replacement credit'
    else:
        raise ValueError(f'Unknown credit type: {credit_type}')

    after_credit = total - coproduct_credit
    to_g_MJ = lambda kg_y: kg_y * 1000.0 / saf_energy
    case = {
        'gross': to_g_MJ(burdens),
        'electricity_credit': to_g_MJ(electricity_credit),
        'other_credits': to_g_MJ(other_credits),
        'net_inventory': to_g_MJ(total),
        'coproduct_credit': to_g_MJ(coproduct_credit),
        'after_credit': to_g_MJ(after_credit),
        'saf': to_g_MJ(after_credit * f_saf),
        'other_fuels': to_g_MJ(after_credit * (1.0 - f_saf)),
        'rows': rows,
        'f_saf': f_saf,
        'case_note': case_note,
        'coproduct_name': coproduct_name,
        'credit_type': credit_type,
    }

    canonical_g_MJ = canonical * 1000.0 / (SAF.LHV / SAF.F_mass / 1000.0)
    if not np.isclose(case['saf'], canonical_g_MJ, rtol=1e-6, atol=1e-5):
        raise ArithmeticError(
            f'{name}: plotted hybrid {case["saf"]:.6g} does not match '
            f'get_allocation_CIs() ({canonical_g_MJ:.6g}) g CO2e/MJ.'
        )
    if credit_type == 'meal_soybean_seed':
        case['meal_kg_y'] = m_meal
        case['meal_gwp_cf'] = meal_gwp_cf

    return case


cases = [
    ('Enzyme-assisted protein', prepare_case(enzyme_system, 'Enzyme-assisted', 'spi')),
    ('Alkaline protein', prepare_case(alkaline_system, 'Alkaline', 'spi')),
    ('Meal coproduct; meal GWP credit', prepare_case(meal_system, 'Meal sale', 'meal_soybean_seed')),
]
has_other_credits = any(c['other_credits'] > 1e-9 for _, c in cases)

labels = ['Gross\nburden', 'Elec.\ncredit']
if has_other_credits:
    labels.append('Other inv.\ncredit')
labels.extend([
    'Net\nGWP',
    'Product\ncredit',
    'Post-credit\n(total)',
    'SAF\nshare',
    'Other\nfuels',
])
n_stages = len(labels)
positions = np.arange(n_stages)

positive_values = []
negative_values = []
for _, case in cases:
    positive_values.extend([
        case['gross'], case['electricity_credit'], case['other_credits'],
        case['net_inventory'], case['coproduct_credit'],
    ])
    negative_values.extend([case['after_credit'], case['saf'], case['other_fuels']])
ymax = max(positive_values) * 1.14
ymin = min(0.0, min(negative_values)) * 1.14

fig, axes = plt.subplots(3, 1, figsize=(7.0, 17.0), sharey=True)
bar_width = 0.62

for ax, (case_name, case) in zip(axes, cases):
    gross_idx = 0
    electricity_idx = 1
    other_credit_idx = 2 if has_other_credits else None
    net_idx = 3 if has_other_credits else 2
    coproduct_idx = net_idx + 1
    after_idx = coproduct_idx + 1
    saf_idx = after_idx + 1
    other_idx = saf_idx + 1

    # Positive process burdens, with consistent category colors in every panel.
    bottom = 0.0
    gross_total_kg = sum(max(v, 0.0) for _, v in case['rows'])
    for label, value in case['rows']:
        if value <= 0:
            continue
        height = value / gross_total_kg * case['gross'] if gross_total_kg else 0.0
        ax.bar(gross_idx, height, bar_width, bottom=bottom,
               color=COLORS.get(label, COLORS['Other / balance']),
               edgecolor='white', linewidth=0.4)
        bottom += height

    ax.bar(electricity_idx, case['electricity_credit'], bar_width,
           color=COLORS['Electricity credit'], edgecolor='white', linewidth=0.45)
    if has_other_credits:
        ax.bar(other_credit_idx, case['other_credits'], bar_width,
               color=COLORS['Other inventory credits'], edgecolor='white', linewidth=0.45)
    ax.bar(net_idx, case['net_inventory'], bar_width,
           color=COLORS['Net inventory GWP'], edgecolor='white', linewidth=0.45)
    ax.bar(coproduct_idx, case['coproduct_credit'], bar_width,
           color=COLORS['Byproduct credit'], edgecolor='white', linewidth=0.45)
    ax.bar(after_idx, case['after_credit'], bar_width,
           color=COLORS['GWP after coproduct credit'], edgecolor='white', linewidth=0.45)
    ax.bar(saf_idx, case['saf'], bar_width,
           color=COLORS['SAF allocation'], edgecolor='white', linewidth=0.45)
    ax.bar(other_idx, case['other_fuels'], bar_width,
           color=COLORS['Other fuels allocation'], edgecolor='white', linewidth=0.45)

    values = [case['gross'], case['electricity_credit']]
    if has_other_credits:
        values.append(case['other_credits'])
    values.extend([
        case['net_inventory'], case['coproduct_credit'], case['after_credit'],
        case['saf'], case['other_fuels'],
    ])
    for xpos, value in zip(positions, values):
        if abs(value) < 1e-10:
            continue
        if value >= 0:
            y, va, offset = value, 'bottom', 4
        else:
            y, va, offset = value, 'top', -4
        ax.annotate(f'{value:.1f}', (xpos, y), xytext=(0, offset),
                    textcoords='offset points', ha='center', va=va,
                    fontsize=8, fontweight='bold', color='#222222')
    title = case_name
    if case['credit_type'] == 'meal_soybean_seed':
        title = f'Meal coproduct: GWP credit ({case["meal_kg_y"]/1e6:.2f} Mkg/y; CF {case["meal_gwp_cf"]:.2f})'
    ax.set_title(title, pad=8, fontweight='bold')
    ax.set_xticks(positions, labels)
    ax.tick_params(axis='x', labelsize=11)
    ax.tick_params(axis='y', labelsize=12)
    ax.axhline(0, color='#333333', linewidth=0.8)
    ax.grid(axis='y', color='#D9D9D9', linewidth=0.6, alpha=0.75)
    ax.set_axisbelow(True)
    ax.set_xlim(-0.55, n_stages - 0.45)
    ax.set_ylim(ymin, ymax)

for ax in axes:
    ax.set_ylabel(r'g CO$_2$e per MJ SAF (LHV)')
fig.suptitle('Hybrid GWP allocation: SPI credit vs meal GWP credit',
             fontsize=18, fontfamily='Arial', fontweight='bold', y=0.995)

legend_handles = [
    Patch(facecolor=COLORS[label], edgecolor='none', label=label)
    for label, _ in CATEGORY_KEYS
]
if any(any(label == 'Other / balance' for label, _ in case['rows']) for _, case in cases):
    legend_handles.append(Patch(facecolor=COLORS['Other / balance'], edgecolor='none', label='Other / balance'))
legend_handles.append(Patch(facecolor=COLORS['Electricity credit'], edgecolor='none',
                            label='Electricity credit (subtracted)'))
if has_other_credits:
    legend_handles.append(Patch(facecolor=COLORS['Other inventory credits'], edgecolor='none',
                                label='Other inventory credits (subtracted)'))
legend_handles.extend([
    Patch(facecolor=COLORS['Byproduct credit'], edgecolor='none', label='Product GWP credit (SPI or meal; positive magnitude)'),
    Patch(facecolor=COLORS['Net inventory GWP'], edgecolor='none', label='Net GWP after inventory credits'),
    Patch(facecolor=COLORS['GWP after coproduct credit'], edgecolor='none', label='GWP after coproduct credit'),
    Patch(facecolor=COLORS['SAF allocation'], edgecolor='none', label='SAF energy allocation'),
    Patch(facecolor=COLORS['Other fuels allocation'], edgecolor='none', label='Other-fuel energy allocation'),
])
fig.legend(handles=legend_handles, loc='lower center', bbox_to_anchor=(0.5, 0.005),
           frameon=False, title='Inventory burdens, credits, and allocation',
           fontsize=16, title_fontsize=16, ncol=2, columnspacing=1.2, handlelength=1.0)
fig.tight_layout(rect=(0, 0.22, 1, 0.96), h_pad=1.2)

OUT = Path(__file__).resolve().parent / 'results'
OUT.mkdir(parents=True, exist_ok=True)
png = OUT / 'hybrid_allocation_comparison.png'
pdf = OUT / 'hybrid_allocation_comparison.pdf'
fig.savefig(png, dpi=600, bbox_inches='tight', facecolor='white')
fig.savefig(pdf, bbox_inches='tight', facecolor='white')
for case_name, case in cases:
    print(f'{case_name}: gross={case["gross"]:.2f}; electricity credit={case["electricity_credit"]:.2f}; '
          f'coproduct credit={case["coproduct_credit"]:.2f}; after credit={case["after_credit"]:.2f}; '
          f'hybrid SAF={case["saf"]:.2f} g CO2e/MJ')
print('Saved PNG:', png)
print('Saved PDF:', pdf)
