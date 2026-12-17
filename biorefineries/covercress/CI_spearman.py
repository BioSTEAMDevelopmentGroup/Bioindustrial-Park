#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Oct 29 23:15:13 2026

@author: princyk2
"""

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import glob, os, sys


import contourplots
_HERE = os.path.dirname(os.path.abspath(__file__))
_RESULTS = os.path.join(_HERE, 'results')
os.makedirs(_RESULTS, exist_ok=True)

ci_data = [
    ('Protein isolate displacement CF', -0.99097),
    ('Soybean GWP CF', 0.66918),
    ('Electricity GWP CF', -0.44918),
    ('Enzyme GWP CF', 0.35009),
    ('Hydrogen GWP CF', 0.18742),
    ('Feedstock GWP CF', 0.14429),
    ('U201 oil recovery', 0.10202),
    ('NaOH GWP CF', 0.06902),
    ('CC Cellulose wt fraction', -0.06970),
    ('CC Water wt fraction', 0.06827),
]

df = pd.DataFrame(
    ci_data,
    columns=['Parameter', 'Spearman']
)

# Sort by absolute Spearman coefficient
df = df.iloc[df['Spearman'].abs().argsort()]

fig, ax = plt.subplots(figsize=(9, 5))

colors = [
    'tab:red' if x < 0 else 'tab:blue'
    for x in df['Spearman']
]

bars = ax.barh(
    df['Parameter'],
    df['Spearman'],
    color=colors,
    edgecolor='black'
)

# Annotate bars
for bar in bars:
    width = bar.get_width()

    ax.text(
        width + (0.02 if width >= 0 else -0.02),
        bar.get_y() + bar.get_height()/2,
        f'{width:.3f}',
        va='center',
        ha='left' if width >= 0 else 'right',
        fontsize=9
    )

ax.axvline(
    0,
    color='black',
    linewidth=1
)

ax.set_xlabel('Spearman Correlation Coefficient')
ax.set_title('Top 10 Hybrid CI Sensitivities')

ax.set_xlim(-1.1, 0.8)

plt.tight_layout()

plt.savefig(
    'Hybrid_CI_Spearman_Tornado.png',
    dpi=600,
    bbox_inches='tight'
)

plt.savefig(
    'Hybrid_CI_Spearman_Tornado.pdf',
    bbox_inches='tight'
)

print('Saved: Hybrid_CI_Spearman_Tornado.png')
print('Saved: Hybrid_CI_Spearman_Tornado.pdf')

plt.show()