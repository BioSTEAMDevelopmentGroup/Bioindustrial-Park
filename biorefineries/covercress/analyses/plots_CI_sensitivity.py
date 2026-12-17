# -*- coding: utf-8 -*-
"""
CoverCress agile — CI plots (oleochemicals/azelaic_plots.py style).

Plot B: box-and-whiskers (Hybrid / Displacement / Economic / Energy) [g/MJ]
Plot C: stacked GWP breakdown % (inputs = 100%, co-product offsets negative)

Prereq:
    %run system_agile.py
    %run model_agile.py
    %run uncertainity_agile.py   # needed for Plot B
    %run analyses/plots_CI_sensitivity.py
"""

# %% Plot B — box and whisker
import glob, os, sys
import numpy as np
import pandas as pd
import contourplots

from biorefineries.covercress.system_agile import (
    SAF, GWP, PRODUCTS, agile,
    get_allocation_CIs, protein_isolate, naphtha_product, green_diesel,
    propane, get_agile_year_breakdown, ENERGY_PRODUCTS, kJ_per_GGE,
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

# Match model_agile / uncertainity_agile (g/MJ)
GWP_units = r"$\mathbf{g}$" + " " + r"$\mathbf{CO}_{2}\mathbf{-eq.}\cdot\mathbf{MJ}^{-1}$"
COL_HYB  = 'CI Hybrid (primary) [g-CO2-eq/MJ]'
COL_DISP = 'CI full displacement [g-CO2-eq/MJ]'
COL_ECON = 'CI economic allocation [g-CO2-eq/MJ]'
COL_EN   = 'CI energy allocation [g-CO2-eq/MJ]'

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
    if not files:
        raise FileNotFoundError('No UA Excel in results/; run uncertainity_agile.py first')
    path = files[0]
    print('Plot B: loading', path)
    df_ua = pd.read_excel(path, sheet_name='LCA results', header=1)
    ci_hyb  = df_ua[COL_HYB].dropna().tolist()
    ci_disp = df_ua[COL_DISP].dropna().tolist()
    ci_econ = df_ua[COL_ECON].dropna().tolist()
    ci_en   = df_ua[COL_EN].dropna().tolist()

cis = get_allocation_CIs()
to_g = cis['to_g_MJ']
baseline_gMJ = [
    to_g(cis['hybrid']),
    to_g(cis['displacement']),
    to_g(cis['economic']),
    to_g(cis['energy']),
]

# y-ticks from data (hybrid can be very negative with RR×SPI credit)
_all = np.asarray(ci_hyb + ci_disp + ci_econ + ci_en + baseline_gMJ, dtype=float)
_all = _all[np.isfinite(_all)]
ymin = np.floor(np.nanmin(_all) / 4.0) * 4.0 - 4.0
ymax = np.ceil(np.nanmax(_all) / 4.0) * 4.0 + 4.0
y_ticks = list(np.arange(ymin, ymax + 1e-9, 4.0))

contourplots.box_and_whiskers_plot(
    uncertainty_data=[ci_hyb, ci_disp, ci_econ, ci_en],
    baseline_values=baseline_gMJ,
    baseline_locations=[1, 2, 3, 4],
    baseline_marker_shapes=['D', 'D', 'D', 'D'],
    baseline_marker_sizes=[10, 10, 10, 10],
    baseline_marker_colors=['w', 'w', 'w', 'w'],
    y_ticks=y_ticks,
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

# %% Plot C — stacked GWP breakdown %
bd = get_agile_year_breakdown('GWP')

burdens_abs = np.array([
    bd['covercress feedstock*'],
    bd['soybean feedstock'],
    bd['hydrogen'],
    bd['citric acid'],
    bd['platinum on alumina'],
    bd['hexane'] + bd['NaOH'] + bd['enzyme'],
    bd['natural gas\n(for steam generation)'],
    bd['natural gas\n(product drying)'],
    bd['net electricity'],
    bd['direct non-biogenic\nemissions'],
], dtype=float)

burden_names = [
    'coverCress feedstock',
    'soybean feedstock',
    'hydrogen',
    'citric acid',
    'Pt/Al2O3',
    'other materials',
    'natural gas(steam)',
    'natural gas (drying)',
    'net electricity',
    'direct non-biogenic',
]
print('burdens_abs:', dict(zip(burden_names, burdens_abs)))

pos = np.maximum(burdens_abs, 0.0)
burdens_sum = float(np.nansum(pos))
scale_to_pct = 100.0 / burdens_sum if burdens_sum else 0.0
inputs_pct = burdens_abs * scale_to_pct  # net electricity stays negative if credit

cis = get_allocation_CIs()
GWP_total = cis['GWP_total']
m_saf = cis['m_saf']
m = {p: agile.flow_rates.get(p, 0.0) for p in PRODUCTS}
OTHER = [naphtha_product, green_diesel, propane]
sales = cis['sales']


def GGE_yr(stream):
    if stream.F_mass <= 0:
        return 0.0
    return m[stream] * (stream.LHV / stream.F_mass) / kJ_per_GGE


GGE = {p: GGE_yr(p) for p in ENERGY_PRODUCTS}
GGE_tot = sum(GGE.values())
GGE_energy = {p: GGE_yr(p) for p in ENERGY_PRODUCTS + [protein_isolate]}
GGE_energy_tot = sum(GGE_energy.values())

# Protein displacement credit already includes RR × CI_SPI in get_allocation_CIs
protein_credit_abs = cis['GWP_protein_credit'] / m_saf  # kg/kg SAF
GWP_after = GWP_total - cis['GWP_protein_credit']

disp_fuels = np.array([m[p] * p.characterization_factors[GWP] for p in OTHER]) / m_saf
econ_fuels = np.array([m[p] * p.price for p in OTHER]) / sales * GWP_total / m_saf
econ_protein = (m[protein_isolate] * protein_isolate.price / sales) * GWP_total / m_saf
energy_coproducts = (
    np.array([GGE_energy[p] for p in OTHER + [protein_isolate]])
    / GGE_energy_tot * GWP_total / m_saf
)
# share of post-protein remainder on other fuels [kg/kg SAF]
hybrid_fuels = np.array([GGE[p] for p in OTHER]) / GGE_tot * GWP_after / m_saf

# Do NOT use abs(): when GWP_after < 0, signs must stay consistent
hyb_fuels_off = -hybrid_fuels * scale_to_pct
hyb_off = np.concatenate([hyb_fuels_off, [-protein_credit_abs * scale_to_pct]])

disp_off = -np.concatenate([disp_fuels, [protein_credit_abs]]) * scale_to_pct
econ_off = -np.concatenate([econ_fuels, [econ_protein]]) * scale_to_pct
en_off = -energy_coproducts * scale_to_pct

credit_names = ['naphtha', 'green diesel', 'propane', 'protein (RR×SPI)']

data = {
    'Hybrid': np.concatenate([inputs_pct, hyb_off]),
    'Displacement': np.concatenate([inputs_pct, disp_off]),
    'Economic': np.concatenate([inputs_pct, econ_off]),
    'Energy': np.concatenate([inputs_pct, en_off]),
}
df = pd.DataFrame(data, index=burden_names + credit_names)

colors_list = (
    [guest_group_colors['Green']] * 5
    + [guest_group_colors['Yellow']]
    + [guest_group_colors['Green']] * 2
    + [guest_group_colors['Blue']]
    + [guest_group_colors['Grey']]
    + [
        guest_group_colors['Orange'],
        guest_group_colors['Dark Orange'],
        guest_group_colors['Purple'],
        guest_group_colors['Red'],
    ]
)

# protein credit alone can exceed ~200% of positive inputs
_stack = np.concatenate([v for v in data.values()])
y_lo = min(-40.0, float(np.nanmin(_stack)) - 20.0)
y_hi = max(120.0, float(np.nanmax(_stack)) + 20.0)
y_ticks_stack = list(np.arange(np.floor(y_lo / 40) * 40, np.ceil(y_hi / 40) * 40 + 1e-9, 40))

contourplots.stacked_bar_plot(
    dataframe=df,
    y_ticks=y_ticks_stack,
    y_label=r"$\mathbf{GWP}_{\mathbf{100}}$" + " " + r"$\mathbf{Breakdown}$",
    y_units='%',
    colors=colors_list[: len(df)],
    hatch_patterns=('\\\\', '//', 'x', '|', '-', '+', 'o', 'O', '.', '*'),
    filename=os.path.join(_RESULTS, 'covercress_agile_CI_breakdown_stacked'),
    fig_width=8,
    fig_height=6,
    xticks_fontsize=12,
    ylabel_fontsize=12,
    yticks_fontsize=12,
    default_fontsize=12,
)

xlsx_path = os.path.join(_RESULTS, 'covercress_agile_CI_breakdown.xlsx')
df.to_excel(xlsx_path)
print('Excel saved:', xlsx_path)
print('Plot C saved.')
print('Protein credit % of +inputs:', -protein_credit_abs * scale_to_pct)