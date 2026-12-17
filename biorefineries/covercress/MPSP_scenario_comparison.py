#!/usr/bin/env python3
"""Compare reported SAF MPSPs across CoverCress scenarios and acreage cases."""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

RESULTS = Path(__file__).resolve().parent / 'results'
RESULTS.mkdir(parents=True, exist_ok=True)

# Scenario numbers are assigned sequentially from the supplied headers.
# SAF annual mass rates are in million kg/year; S7 scale-up has a separate
# hourly SAF product flow and 350 operating days.
data = [
    ('6,000 acres', 'S1', 2_598, 60, 0.73, 1.300339, 'year not specified'),
    ('10,000 acres', 'S2', 2_598, 100, 0.81, 1.261927618, 'year not specified'),
    ('10,000 acres', 'S3', 4_368, 60, 0.11, 2.165039, 'year not specified'),
    ('10,000 acres', 'S4', 1_274, 200, 1.95, 0.650336, 'year not specified'),
    ('15,000 acres', 'S5', 6_370, 60, -0.22, 3.188204, 'year not specified'),
    ('15,000 acres', 'S6', 3_832, 100, 0.23, 1.92807, 'year not specified'),
    ('15,000 acres', 'S7', 1_911, 200, 1.18, 0.975545885, 'year not specified'),
    ('3 million acres', 'S7 scale-up', None, None, -2.05, None, '2023 USD'),
]
df = pd.DataFrame(data, columns=[
    'Acreage', 'Scenario', 'CC flow (kg/hr)', 'CC days', 'MPSP ($/L)',
    'SAF (million kg/y)', 'Price basis'
])
TOTAL_DAYS = 260
SAF_DENSITY_KG_L = 0.78
LITERS_PER_US_GALLON = 3.785411784
TARGET_MGAL_Y = 1_000.0

# The first seven cases use the annual SAF mass rates provided. For the S7
# scale-up case, calculate annual mass from 27,900 kg/h for 350 days.
scaleup = df['Scenario'].eq('S7 scale-up')
df.loc[scaleup, 'SAF (million kg/y)'] = 27_900 * 24 * 350 / 1e6
df['SAF (million US gal/y)'] = (
    df['SAF (million kg/y)'] / SAF_DENSITY_KG_L / LITERS_PER_US_GALLON
)
df['Target share (%)'] = df['SAF (million US gal/y)'] / TARGET_MGAL_Y * 100
df['Soybean days'] = TOTAL_DAYS - df['CC days']
seasonal = df['CC days'].notna()
if (df.loc[seasonal, 'Soybean days'] < 0).any():
    raise ValueError('CoverCress days cannot exceed the 260-day combined operating season.')
df['Label'] = df.apply(
    lambda r: (
        f"{r['Acreage']} | {r['Scenario']} | CC {int(r['CC flow (kg/hr)']):,} kg/hr, "
        f"{int(r['CC days'])} d; soy {int(r['Soybean days'])} d"
        if pd.notna(r['CC days']) else
        f"{r['Acreage']} | S7 scale-up | SAF 27,900 kg/hr, 350 d"
    ) + (' | 2023 USD' if r['Price basis'] == '2023 USD' else ''),
    axis=1,
)

palette = {
    '6,000 acres': '#4C78A8',
    '10,000 acres': '#59A14F',
    '15,000 acres': '#F28E2B',
    '3 million acres': '#B05AA1',
}
colors = [palette[a] for a in df['Acreage']]

fig, (ax, ax_prod, ax_days) = plt.subplots(
    3, 1, figsize=(14, 12), gridspec_kw={'height_ratios': (2.6, 1.8, 1.0)}
)
y = range(len(df))
bars = ax.barh(y, df['MPSP ($/L)'], color=colors, edgecolor='white', linewidth=0.7)
for bar, val, basis in zip(bars, df['MPSP ($/L)'], df['Price basis']):
    offset = 0.045
    if val <= -0.5:
        x = val + offset
        ha, color = 'left', 'white'
    else:
        x = val + offset if val >= 0 else val - offset
        ha, color = ('left' if val >= 0 else 'right'), '#222222'
    value_label = f'${val:.2f}/L' if val >= 0 else f'-${abs(val):.2f}/L'
    ax.text(x,
            bar.get_y() + bar.get_height()/2,
            value_label + ('*' if basis == '2023 USD' else ''),
            va='center', ha=ha, fontsize=9, color=color)

ax.set_yticks(list(y), df['Label'])
ax.invert_yaxis()
ax.axvline(0, color='#222222', linewidth=0.9)
ax.set_xlabel('Minimum selling price ($/L)', fontsize=12)
ax.set_title('SAF minimum selling price by acreage and scenario',
             fontsize=15, weight='bold', pad=12)
ax.grid(axis='x', color='#DDDDDD', linewidth=0.65)
ax.set_axisbelow(True)
ax.tick_params(axis='y', labelsize=9)
ax.tick_params(axis='x', labelsize=10)
fig.text(0.01, 0.01,
         'SAF mass rates converted using density 0.78 kg/L and 3.785411784 L/US gal. '
         'The dashed target is 1 billion US gal/y by 2030. S7 scale-up: 27,900 kg SAF/h × 350 d/y; '
         'its MPSP is −$2.05/L (2023 USD, carried from the earlier S7 designation). '
         'Other MPSP dollar years and soybean flow rates were not specified. '
         'Seasonal cases use 260 total days; scale-up operates 350 d/y.',
         ha='left', va='bottom', fontsize=8, color='#444444')

# Annual SAF output and progress to the 1-billion-US-gallon/year target.
production = df['SAF (million US gal/y)'].to_numpy()
ax_prod.set_xscale('log')
ax_prod.set_xlim(0.1, 1500)
for ypos, value, share, color in zip(y, production, df['Target share (%)'], colors):
    ax_prod.hlines(ypos, 0.1, value, color=color, linewidth=7, alpha=0.9)
    ax_prod.scatter(value, ypos, color=color, edgecolor='white', linewidth=0.7, s=42, zorder=3)
    ax_prod.annotate(f'{value:.2f} Mgal/y ({share:.3g}% target)',
                     (value, ypos), xytext=(7, 0), textcoords='offset points',
                     va='center', fontsize=8)
ax_prod.axvline(TARGET_MGAL_Y, color='#B22222', linestyle='--', linewidth=1.5)
ax_prod.text(0.99, 0.97, '2030 target: 1,000 Mgal/y',
             transform=ax_prod.transAxes, color='#8B1A1A',
             ha='right', va='top', fontsize=9)
ax_prod.set_yticks(list(y), [''] * len(df))
ax_prod.invert_yaxis()
ax_prod.set_xlabel('Annual SAF production (million US gallons/year; logarithmic scale)', fontsize=10)
ax_prod.set_title('Production compared with the 2030 target', fontsize=12, weight='bold')
ax_prod.grid(axis='x', which='both', color='#DDDDDD', linewidth=0.6)
ax_prod.set_axisbelow(True)
ax_prod.tick_params(axis='x', labelsize=9)

# Fixed-season operating-day tradeoff, including seasonal cases only.
cc_days = list(range(60, TOTAL_DAYS + 1))
soy_days = [TOTAL_DAYS - day for day in cc_days]
ax_days.plot(cc_days, soy_days, color='#4C78A8', linewidth=2)
scenario_days = sorted(df.loc[seasonal, 'CC days'].unique())
ax_days.scatter(scenario_days, [TOTAL_DAYS - day for day in scenario_days],
                color='#E45756', edgecolor='white', linewidth=0.8, s=55, zorder=3)
for day in scenario_days:
    offset = (8, -14) if day == min(scenario_days) else (5, 6)
    vertical_alignment = 'top' if day == min(scenario_days) else 'bottom'
    ax_days.annotate(f'CC {day} / soy {TOTAL_DAYS - day}',
                     (day, TOTAL_DAYS - day), xytext=offset,
                     textcoords='offset points', fontsize=8,
                     va=vertical_alignment)
ax_days.set_xlim(50, 270)
ax_days.set_ylim(-8, 215)
ax_days.set_xlabel('CoverCress operating days', fontsize=11)
ax_days.set_ylabel('Soybean days', fontsize=11)
ax_days.set_title('Fixed 260-day operating-season split', fontsize=11, pad=6)
ax_days.grid(color='#DDDDDD', linewidth=0.6)
ax_days.set_axisbelow(True)
fig.tight_layout(rect=(0, 0.075, 1, 1), h_pad=1.2)

png = RESULTS / 'MPSP_scenario_comparison.png'
pdf = RESULTS / 'MPSP_scenario_comparison.pdf'
fig.savefig(png, dpi=600, bbox_inches='tight', facecolor='white')
fig.savefig(pdf, bbox_inches='tight', facecolor='white')
print(f'Saved: {png}')
print(f'Saved: {pdf}')
