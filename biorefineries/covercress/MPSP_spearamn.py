#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Oct 29 23:05:52 2026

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
# =========================
# MPSP sensitivities
# =========================
import pandas as pd
import matplotlib.pyplot as plt

data = [
    ('Covercress feed flow rate [kg/hr]', -0.013263311),
    ('Soybean feed flow rate [kg/hr]', -0.04110792),
    ('Covercress price [USD/kg]', 0.022934682),
    ('Soybean price [USD/kg]', 0.053238214),
    ('Hexane price [USD/kg]', -0.022546467),
    ('Natural gas price [USD/kg]', 0.005121393),
    ('Electricity price [USD/kWh]', -0.011575419),
    ('Hydrogen price [USD/kg]', 0.028169232),
    ('Enzyme price [USD/kg]', 0.005389687),
    ('NaOH price [USD/kg]', 0.023607675),
    ('Citric acid price [USD/kg]', -0.026237468),
    ('Pt/Al2O3 catalyst price [USD/kg]', -0.007151037),
    ('Naphtha price [USD/kg]', 0.001816133),
    ('Green diesel price [USD/kg]', -0.125151312),
    ('Propane price [USD/kg]', 0.006852879),
    ('E101 oil target concentration [fraction]', 0.023750806),
    ('U203 protein split to spent solids [fraction]', 0.08011511),
    ('Feedstock GWP CF [kg CO2-eq/kg]', 0.026132083),
    ('Soybean GWP CF [kg CO2-eq/kg]', 0.004565521),
    ('Hexane GWP CF [kg CO2-eq/kg]', -0.001569446),
    ('Hydrogen GWP CF [kg CO2-eq/kg]', -0.019374882),
    ('NaOH GWP CF [kg CO2-eq/kg]', 0.004159545),
    ('Enzyme GWP CF [kg CO2-eq/kg]', 0.026891803),
    ('Citric acid GWP CF [kg CO2-eq/kg]', 0.00061859),
    ('Pt/Al2O3 GWP CF [kg CO2-eq/kg]', -0.005322259),
    ('CH4 GWP CF [kg CO2-eq/kg]', 0.019692855),
    ('Electricity GWP CF [kg CO2-eq/kWh]', -0.014655269),
    ('Protein isolate displacement CF [kg CO2-eq/kg]', 0.001273103),
    ('Naphtha displacement CF [kg CO2-eq/kg]', -0.030193701),
    ('Green diesel displacement CF [kg CO2-eq/kg]', -0.000385655),
    ('Propane displacement CF [kg CO2-eq/kg]', -0.001185008),
    ('R301 excess H2 [fraction]', -0.001116623),
    ('R302 excess H2 [fraction]', -0.014293124),
    ('R301 HDO cracking [fraction]', -0.038196857),
    ('R301 FFA parallel 0 [fraction]', -0.015272404),
    ('R301 FFA parallel 1 [fraction]', 0.034728942),
    ('R301 FFA parallel 2 [fraction]', 0.02314843),
    ('R302 hydrocracking C18 w0 [fraction]', 0.052665646),
    ('R302 hydrocracking C18 w1 [fraction]', -0.028673946),
    ('R302 hydrocracking C18 w2 [fraction]', -0.049481979),
    ('R302 hydrocracking C18 w3 [fraction]', -0.017492496),
    ('R302 HCK C17 w0 [fraction]', 0.029750358),
    ('R302 HCK C17 w1 [fraction]', -0.02393964),
    ('R302 HCK C17 w2 [fraction]', 0.007284233),
    ('R302 isomerization octane [fraction]', 0.006725933),
    ('R302 isomerization nonane [fraction]', 0.01993427),
    ('R302 isomerization decane [fraction]', 0.018962606),
    ('R302 isomerization undecane [fraction]', -0.011164416),
    ('R302 isomerization tetradecane [fraction]', -0.049226373),
    ('R302 isomerization pentadecane [fraction]', -0.000706701),
    ('R302 isomerization heptadecane [fraction]', 0.009160384),
    ('R302 isomerization octadecane [fraction]', 0.001394114),
    ('R301 HDO saturation 0 [fraction]', -0.0206645),
    ('R301 HDO saturation 1 [fraction]', 0.007429658),
    ('R301 HDO saturation 2 [fraction]', -0.025822038),
    ('CC glucose [wt fraction]', -0.000103922),
    ('CC OOO [wt fraction]', 0.020747921),
    ('CC LLL [wt fraction]', 0.011273857),
    ('CC LnLnLn [wt fraction]', 0.035980693),
    ('CC SSS [wt fraction]', 0.031025865),
    ('CC NHP [wt fraction]', -0.034265638),
    ('CC protein [wt fraction]', -0.015719657),
    ('CC ash [wt fraction]', -0.013711286),
    ('CC lignin [wt fraction]', 0.003823679),
    ('CC water [wt fraction]', 0.033485461),
    ('CC PPP [wt fraction]', 0.004714873),
    ('CC sucrose [wt fraction]', -0.001156158),
    ('CC cellulose [wt fraction]', -0.022789869),
    ('CC hemicellulose [wt fraction]', -0.046347415),
    ('Hexane loss [kg/t]', -0.043305264),
    ('U201 oil recovery [%]', 0.009997175),
    ('R302 isomerization dodecane [fraction]', 0.018131273),
    ('R302 isomerization tridecane [fraction]', 0.054514034),
    ('R302 isomerization hexadecane [fraction]', 0.028963876),
    ('R302 HCK C16 w0 [fraction]', 0.007329105),
    ('R302 HCK C16 w1 [fraction]', -0.027229736),
    ('Mineral oil [L/m3]', -0.00121233),
    ('Catalyst lifetime [hours]', -0.05703452),
]

df = pd.DataFrame(data, columns=["Parameter", "Spearman"])

# Show the ten strongest remaining MPSP associations. Protein-isolate price and
# both operating-day factors are excluded from this input set; rank by absolute
# coefficient while retaining each coefficient's sign in the bars.
df = df.assign(_abs_rho=df['Spearman'].abs()).sort_values(
    '_abs_rho', ascending=False
).head(10)
# barh places the first row at the bottom, so ascending order puts the strongest
# association at the top of the tornado.
df = df.sort_values('_abs_rho', ascending=True).drop(columns='_abs_rho')

fig, ax = plt.subplots(figsize=(9, max(8, 0.26 * len(df))))

colors = ['tab:red' if x < 0 else 'tab:blue'
          for x in df['Spearman']]

bars = ax.barh(
    df['Parameter'],
    df['Spearman'],
    color=colors,
    edgecolor='black'
)

# Add coefficient values
for bar in bars:
    width = bar.get_width()

    ax.text(
        width + (0.0015 if width >= 0 else -0.0015),
        bar.get_y() + bar.get_height()/2,
        f'{width:.3f}',
        va='center',
        ha='left' if width >= 0 else 'right',
        fontsize=9
    )

ax.axvline(0, color='black', linewidth=1)

ax.set_xlabel('Spearman Correlation Coefficient')
ax.set_title('Top 10 MPSP sensitivities (excluding protein isolate price and operating days)')

limit = max(0.14, float(df['Spearman'].abs().max()) * 1.18)
ax.set_xlim(-limit, limit)
ax.grid(axis='x', color='#DDDDDD', linewidth=0.6, zorder=0)
ax.set_axisbelow(True)

plt.tight_layout()

plt.savefig(
    os.path.join(_RESULTS, 'MPSP_Spearman_Tornado.png'),
    dpi=600,
    bbox_inches='tight'
)

plt.savefig(
    os.path.join(_RESULTS, 'MPSP_Spearman_Tornado.pdf'),
    bbox_inches='tight'
)

print('Saved: MPSP_Spearman_Tornado.png')
print('Saved: MPSP_Spearman_Tornado.pdf')

plt.show()
print(f'Plot saved: {os.path.join(_RESULTS, "MPSP_Spearman_Tornado.png")}')
