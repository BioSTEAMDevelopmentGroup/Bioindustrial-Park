#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Oct  7 09:00:51 2026

@author: princyk2
"""

# -*- coding: utf-8 -*-
"""
CoverCress agile — CI plots (oleochemicals/azelaic_plots.py style).

 Plot B: box-and-whiskers (Hybrid / Displacement / Economic / Energy)
 Plot C: paper-style GWP share — SAF (%) vs Co-products (%)

Prereq:
    %run system_agile.py
    %run model_agile.py
    %run uncertainity_agile.py   # needed for Plot B (CI columns)
    %run analyses/plots_CI_sensitivity.py
"""

# %% box and whisker  (Plot B) — Hybrid / Displacement / Economic / Energy
import glob, os, sys
import numpy as np
import pandas as pd
import contourplots
from thermosteam.utils.colors import colors
from biorefineries.covercress.system_agile import (
    SAF, GWP, PRODUCTS, agile, covercress_mode, agile_GWP_yr,
    get_allocation_CIs, protein_isolate, naphtha_product, green_diesel,
    propane, _make_mode_LCA,
)

_HERE = os.path.dirname(os.path.abspath(__file__))
_RESULTS = os.path.join(_HERE, 'results')
os.makedirs(_RESULTS, exist_ok=True)

guest_group_colors = {
    'Light Green': np.array([0.631, 0.820, 0.651]),
    'Medium Green': np.array([0.812, 0.910, 0.824]),
    'Green': np.array([121/255, 191/255, 130/255]),
    'Blue': np.array([96/255, 193/255, 207/255]),
    'Grey': np.array([144/255, 145/255, 142/255]),
    'Red': np.array([237/255, 88/255, 111/255]),
    'Purple': np.array([162/255, 128/255, 185/255]),
    'Orange': np.array([249/255, 143/255, 96/255]),
    'Yellow': np.array([243/255, 195/255, 84/255]),
    'Dark Green': np.array([77/255, 126/255, 83/255]),
    'Dark Blue': np.array([53/255, 118/255, 127/255]),
    'Dark Grey': np.array([78/255, 78/255, 78/255]),
    'Dark Red': np.array([156/255, 75/255, 80/255]),
    'Dark Purple': np.array([76/255, 56/255, 90/255]),
    'Dark Orange': np.array([167/255, 95/255, 62/255]),
    'Dark Yellow': np.array([171/255, 137/255, 55/255]),
}
GWP_units = r"$\mathbf{kg}$" + " " + r"$\mathbf{CO}_{2}\mathbf{-eq.}\cdot\mathbf{kg}^{-1}$"

COL_HYB  = 'CI Hybrid (primary) [kg-CO2-eq/kg]'
COL_DISP = 'CI full displacement [kg-CO2-eq/kg]'
COL_ECON = 'CI economic allocation [kg-CO2-eq/kg]'
COL_EN   = 'CI energy allocation [kg-CO2-eq/kg]'

ci_hyb = ci_disp = ci_econ = ci_en = None

rd = globals().get('results_dict', None)
if rd is None:
    rd = getattr(sys.modules.get('__main__', None), 'results_dict', None)

if rd is not None:
    try:
        ci_hyb  = list(rd['Uncertainty']['CI_Hybrid']['agile'])
        ci_disp = list(rd['Uncertainty']['CI_Displacement']['agile'])
        ci_econ = list(rd['Uncertainty']['CI_Economic']['agile'])
        ci_en   = list(rd['Uncertainty']['CI_Energy']['agile'])
        print('Plot B: using results_dict')
    except Exception as e:
        print('results_dict missing CI:', e)

if ci_hyb is None:
    files = sorted(
        [f for f in glob.glob(os.path.join(_RESULTS, '*_1_full_evaluation.xlsx'))
         if not os.path.basename(f).startswith('~$')],
        key=os.path.getmtime, reverse=True,
    )
    path = files[0]
    print('Plot B: loading', path)
    df_ua = pd.read_excel(path, sheet_name='LCA results', header=1)
    ci_hyb  = df_ua[COL_HYB].dropna().tolist()
    ci_disp = df_ua[COL_DISP].dropna().tolist()
    ci_econ = df_ua[COL_ECON].dropna().tolist()
    ci_en   = df_ua[COL_EN].dropna().tolist()

cis = get_allocation_CIs()

contourplots.box_and_whiskers_plot(
    uncertainty_data=[ci_hyb, ci_disp, ci_econ, ci_en],
    baseline_values=[cis['hybrid'], cis['displacement'], cis['economic'], cis['energy']],
    baseline_locations=[1, 2, 3, 4],
    baseline_marker_shapes=['D', 'D', 'D', 'D'],
    baseline_marker_sizes=[10, 10, 10, 10],
    baseline_marker_colors=['w', 'w', 'w', 'w'],
    y_ticks=[-28, -24, -20, -16, -12, -8, -4, 0, 4, 8, 12],
    boxcolor=guest_group_colors['Green'],
    x_tick_labels=[
        'Hybrid\n(primary)',
        'Full\ndisplacement',
        'Economic\nallocation',
        'Energy\nallocation',
    ],
    show_x_ticks=True,
    y_label=r"$\mathbf{CI}$",
    y_units=GWP_units,
    fig_height=17, fig_width=17, box_width=0.6,
    save_file=True,
    filename=os.path.join(_RESULTS, 'covercress_agile_CI_methods_box'),
    dpi=1000,
)

# %% Plot C — paper-style SAF % vs Co-products % (from system_agile)
cis = get_allocation_CIs()
GWP_total = cis['GWP_total']
m_saf = cis['m_saf']
def share_saf(ci_kg_per_kg):
    return ci_kg_per_kg * m_saf / GWP_total * 100.0
saf_h  = share_saf(cis['hybrid'])
saf_d  = share_saf(cis['displacement'])
saf_ec = share_saf(cis['economic'])
saf_e  = share_saf(cis['energy'])
df = pd.DataFrame(
    {
        'Hybrid': [saf_h, 100.0 - saf_h],
        'Displacement': [saf_d, 100.0 - saf_d],
        'Economic': [saf_ec, 100.0 - saf_ec],
        'Energy': [saf_e, 100.0 - saf_e],
    },
    index=['SAF', 'Co-products'],
)
print(df)
print('meal/seed credit [kg/yr]:', cis['GWP_protein_credit'])
print('GWP_total [kg/yr]:', GWP_total)
colors_list = [guest_group_colors['Green'], guest_group_colors['Orange']]
contourplots.stacked_bar_plot(
    dataframe=df,
    y_ticks=list(np.arange(-100, 220, 20)),
    y_label=r"$\mathbf{GWP}_{\mathbf{100}}$" + " " + r"$\mathbf{share}$",
    y_units='%',
    colors=colors_list,
    hatch_patterns=('\\\\', '//'),
    filename=os.path.join(_RESULTS, 'covercress_agile_CI_breakdown_stacked'),
    fig_width=8,
    fig_height=6,
    xticks_fontsize=12,
    ylabel_fontsize=12,
    yticks_fontsize=12,
    default_fontsize=12,
)
xlsx_path = os.path.join(_RESULTS, 'covercress_agile_CI_breakdown.xlsx')
with pd.ExcelWriter(xlsx_path, engine='openpyxl') as writer:
    df.to_excel(writer, sheet_name='GWP_share_%')
    pd.Series({
        'GWP_total_kg_yr': cis['GWP_total'],
        'meal_seed_credit_kg_yr': cis['GWP_protein_credit'],
        'm_saf_kg_yr': cis['m_saf'],
        'CI_hybrid': cis['hybrid'],
        'CI_displacement': cis['displacement'],
        'CI_economic': cis['economic'],
        'CI_energy': cis['energy'],
    }, name='value').to_excel(writer, sheet_name='Totals')
print('Excel saved:', xlsx_path)
print('Plot C saved.')
