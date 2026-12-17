#!/usr/bin/env python3
"""Inventory and product-credit Spearman sensitivities for hybrid SAF CI."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd

RESULTS = Path(__file__).resolve().parent / 'results'
RESULTS.mkdir(parents=True, exist_ok=True)

# Only inventory GWP characterization factors and product/coproduct
# displacement factors are included. Protein-isolate displacement is excluded
# per the preceding sensitivity selection. Signs show correlation direction.
data = [
    ('Feedstock GWP CF', 0.013300068, 'Inventory GWP factor'),
    ('Soybean GWP CF', -0.00203791, 'Inventory GWP factor'),
    ('Hexane GWP CF', 0.025406475, 'Inventory GWP factor'),
    ('Hydrogen GWP CF', 0.029889555, 'Inventory GWP factor'),
    ('NaOH GWP CF', -0.002227229, 'Inventory GWP factor'),
    ('Enzyme GWP CF', -0.007750583, 'Inventory GWP factor'),
    ('Citric acid GWP CF', 0.006821057, 'Inventory GWP factor'),
    ('Pt/Al2O3 GWP CF', -0.008093081, 'Inventory GWP factor'),
    ('CH4 GWP CF', -0.018760085, 'Inventory GWP factor'),
    ('Electricity GWP CF', -0.012729776, 'Inventory GWP factor'),
    ('Naphtha displacement CF', -0.021825208, 'Product displacement factor'),
    ('Green diesel displacement CF', -0.03361459, 'Product displacement factor'),
    ('Propane displacement CF', 0.015365911, 'Product displacement factor'),
]
df = pd.DataFrame(data, columns=['Parameter', 'Spearman', 'Group'])

# barh places the first row at the bottom; ascending order puts the strongest
# absolute correlation at the top.
df['_abs_rho'] = df['Spearman'].abs()
df = df.sort_values('_abs_rho', ascending=True)

fig, ax = plt.subplots(figsize=(9, 7.2))
group_colors = {
    'Inventory GWP factor': '#2878A8',
    'Product displacement factor': '#D17A22',
}
colors = [group_colors[group] for group in df['Group']]
bars = ax.barh(df['Parameter'], df['Spearman'], color=colors,
               edgecolor='black', linewidth=0.55)

limit = float(df['Spearman'].abs().max()) * 1.30
for bar in bars:
    value = bar.get_width()
    offset = limit * 0.018
    ax.text(value + (offset if value >= 0 else -offset),
            bar.get_y() + bar.get_height() / 2,
            f'{value:.3f}', va='center',
            ha='left' if value >= 0 else 'right', fontsize=10)

ax.axvline(0, color='#222222', linewidth=0.9)
ax.set_xlim(-limit, limit)
ax.set_xlabel("Spearman's rank correlation with hybrid CI", fontsize=12)
ax.set_title('Hybrid CI: inventory and product displacement factors',
             fontsize=15, weight='bold')
ax.grid(axis='x', color='#DDDDDD', linewidth=0.65)
ax.set_axisbelow(True)
ax.tick_params(axis='both', labelsize=10)
ax.legend(handles=[
    Patch(facecolor=group_colors[label], edgecolor='black', label=label)
    for label in group_colors
], loc='lower right', frameon=False, fontsize=9)
fig.tight_layout()

png = RESULTS / 'CI_Hybrid_Spearman_Tornado.png'
pdf = RESULTS / 'CI_Hybrid_Spearman_Tornado.pdf'
fig.savefig(png, dpi=600, bbox_inches='tight', facecolor='white')
fig.savefig(pdf, bbox_inches='tight', facecolor='white')
print(f'Saved: {png}')
print(f'Saved: {pdf}')
