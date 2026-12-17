#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Nov 24 14:36:35 2026

@author: princyk2
"""

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CoverCress + Soybean agile uncertainty

Prereq:
    %runfile .../covercress/system_agile.py --wdir
    %runfile .../covercress/model_agile.py --wdir
"""

from warnings import filterwarnings
filterwarnings('ignore')

import numpy as np
if not hasattr(np, 'asfarray'):
    def asfarray(a, dtype=np.float64):
        return np.asarray(a, dtype=dtype)
    np.asfarray = asfarray

import pandas as pd
import biosteam as bst
import contourplots
import time
import os
from datetime import datetime
from matplotlib import pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from biosteam.utils import CABBI_colors
import textwrap

print('\n\nLoading system ...')
from biorefineries.covercress import model_agile as models
from biorefineries.covercress.system_agile import (
    covercress_mode,
    soybean_mode,
    SAF,
    agile,
    _make_mode_LCA,
    get_allocation_CIs,
    covercress_sys,
    soybean_sys,
    kJ_per_GGE,
)

print('\nLoaded system.')


class Timer:
    def __init__(self):
        self.start_time = None

    def tic(self):
        self.start_time = time.perf_counter()

    def toc(self):
        if self.start_time is None:
            return
        elapsed = time.perf_counter() - self.start_time
        print(f'Elapsed time: {elapsed:.2f} seconds')
        return elapsed


covercress_filepath = os.path.dirname(models.__file__)
covercress_results_filepath = os.path.join(
    covercress_filepath, 'analyses', 'results', ''
)
os.makedirs(covercress_results_filepath, exist_ok=True)

model = models.covercress_model
tea = models.saf_tea
get_MSP = models.get_MSP
get_yield = models.get_yield
get_GWP = models.get_GWP
get_lca = models.get_lca

# %%
N_simulations_per_mode = 1000 # use 10 for a quick test
percentiles = [0, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 1]
notification_interval = 10

# Must match model_agile Metric names exactly (capitalization)
CI_HYBRID_COL = None
CI_DISP_COL = None
CI_MASS_COL = None
CI_ENERGY_COL = None
CI_ECON_COL = None
CI_TOTAL_COL = None

def _bior_col(substr):
    cols = list(model.table.Biorefinery.columns)
    hits = [c for c in cols if substr.lower() in str(c).lower()]
    if not hits:
        raise KeyError(f'No column containing {substr!r}. Have: {cols}')
    return hits[0]
results_dict = {
    'Baseline': {
        'MPSP': {}, 'CI': {}, 'FEC': {}, 'Yield': {},
        'CI_Hybrid': {}, 'CI_Displacement': {}, 'CI_Mass': {},
        'CI_Energy': {}, 'CI_Economic': {},
        'GWP Breakdown': {}, 'FEC Breakdown': {},
    },
    'Uncertainty': {
        'MPSP': {}, 'CI': {}, 'FEC': {}, 'Yield': {},
        'CI_Hybrid': {}, 'CI_Displacement': {}, 'CI_Mass': {},
        'CI_Energy': {}, 'CI_Economic': {},
    },
    'Sensitivity': {
        'Spearman': {
            'MPSP': {}, 'CI': {}, 'FEC': {}, 'Yield': {},
            'CI_Hybrid': {}, 'CI_Displacement': {}, 'CI_Mass': {},
            'CI_Economic': {},
        },
    },
}

modes = ['agile']
parameter_distributions_filenames = [
    'parameter-distributions_agile_band.xlsx',
]

# %%
timer = Timer()
timer.tic()
np.random.seed(3221)

for i in range(len(modes)):
    mode = modes[i]
    parameter_distributions_filename = os.path.join(
        covercress_filepath,
        'analyses',
        'parameter_distributions',
        parameter_distributions_filenames[i],
    )
    print(f'\n\nLoading parameter distributions ({mode}) ...')
    model.parameters = ()
    model.load_parameter_distributions(
        parameter_distributions_filename, models.namespace_dict
    )
    print(f'\nLoaded parameter distributions ({mode}).')

    parameters = model.get_parameters()

    print('\n\nLoading samples ...')
    samples = model.sample(N=N_simulations_per_mode, rule='L')
    model.load_samples(samples)
    print('\nLoaded samples.')

    model.exception_hook = 'warn'

    print('\n\nSimulating baseline ...')
    # for _ in range(3):                      # 2–3 throwaways
    #    model.metrics_at_baseline()                 # discard cold start
    baseline_initial = model.metrics_at_baseline()
    baseline = pd.DataFrame(
        data=np.array([[j for j in baseline_initial.values]]),
        columns=baseline_initial.keys(),
    )

    # Do NOT store plot diamonds here via get_CI_*_gMJ() (can be stale ~44 g/MJ).
    # Breakdowns only (stacked bars).
    from biorefineries.covercress.system_agile import get_agile_year_breakdown

    gwp_bd = get_agile_year_breakdown('GWP')
    fec_bd = get_agile_year_breakdown('FEC')
    results_dict['Baseline']['FEC'][mode] = tot_FEC = sum(fec_bd.values())

    results_dict['Baseline']['GWP Breakdown'][mode] = {
        'CoverCress feedstock': gwp_bd['covercress feedstock*'],
        'Soybean feedstock': gwp_bd['soybean feedstock'],
        'citric acid': gwp_bd['citric acid'],
        'hexane': gwp_bd['hexane'],
        'hydrogen': gwp_bd['hydrogen'],
        'platinum on alumina': gwp_bd['platinum on alumina'],
        'NaOH': gwp_bd['NaOH'],
        'enzyme': gwp_bd['enzyme'],
        'natural gas\n(for steam generation)': gwp_bd['natural gas\n(for steam generation)'],
        'natural gas\n(product drying)': gwp_bd['natural gas\n(product drying)'],
        'net electricity': gwp_bd['net electricity'],
        'direct non-biogenic\nemissions': gwp_bd['direct non-biogenic\nemissions'],
    }
    tot_positive_GWP = sum(
        v for v in results_dict['Baseline']['GWP Breakdown'][mode].values() if v > 0
    )
    for k, v in list(results_dict['Baseline']['GWP Breakdown'][mode].items()):
        results_dict['Baseline']['GWP Breakdown'][mode][k] = (
            v / tot_positive_GWP if tot_positive_GWP else 0.0
        )

    results_dict['Baseline']['FEC Breakdown'][mode] = {
        'CoverCress feedstock': fec_bd['covercress feedstock*'],
        'Soybean feedstock': fec_bd['soybean feedstock'],
        'citric acid': fec_bd['citric acid'],
        'hexane': fec_bd['hexane'],
        'hydrogen': fec_bd['hydrogen'],
        'platinum on alumina': fec_bd['platinum on alumina'],
        'NaOH': fec_bd['NaOH'],
        'enzyme': fec_bd['enzyme'],
        'natural gas\n(for steam generation)': fec_bd['natural gas\n(for steam generation)'],
        'natural gas\n(for product drying)': fec_bd['natural gas\n(product drying)'],
        'net electricity': fec_bd['net electricity'],
    }
    tot_positive_FEC = sum(
        v for v in results_dict['Baseline']['FEC Breakdown'][mode].values() if v > 0
    )
    for k, v in list(results_dict['Baseline']['FEC Breakdown'][mode].items()):
        results_dict['Baseline']['FEC Breakdown'][mode][k] = (
            v / tot_positive_FEC if tot_positive_FEC else 0.0
        )

    print('\nSimulated initial baseline (metrics_at_baseline done).')
    print('\n\nEvaluating ...')
    model.evaluate(
        notify=notification_interval, autoload=None, autosave=None, file=None
    )
    print('\nFinished evaluation.')
    CI_HYBRID_COL = _bior_col('CI hybrid')
    CI_DISP_COL = _bior_col('full displacement')
    CI_MASS_COL = _bior_col('mass allocation')
    CI_ENERGY_COL = _bior_col('energy allocation')
    CI_ECON_COL = _bior_col('economic allocation')
    CI_TOTAL_COL = _bior_col('Total CI')
    try:
        print('Biorefinery metric columns:')
        for col in model.table.Biorefinery.columns:
            print(' ', col)
    except Exception:
        pass

    print('\n\nRe-simulating baseline ...')
    try:
        baseline_end = model.metrics_at_baseline()
    except Exception as e:
        print('Re-baseline skipped:', type(e).__name__, e)
        baseline_end = baseline_initial
    print('\nRe-simulated baseline (end).')

    dateTimeObj = datetime.now()
    minute = (
        '0' + str(dateTimeObj.minute)
        if len(str(dateTimeObj.minute)) == 1
        else str(dateTimeObj.minute)
    )
    file_to_save = (
        covercress_results_filepath
        + '_covercress_agile_%s.%s.%s-%s.%s'
        % (
            dateTimeObj.year,
            dateTimeObj.month,
            dateTimeObj.day,
            dateTimeObj.hour,
            minute,
        )
        + '_'
        + str(N_simulations_per_mode)
        + 'sims'
    )

    baseline_end_df = pd.DataFrame(
        data=[list(baseline_end.values)], columns=baseline_end.keys()
    )
    baseline = pd.concat([baseline, baseline_end_df], ignore_index=True)
    baseline.index = ('initial', 'end')
    baseline.to_excel(file_to_save + '_' + mode + '_0_baseline.xlsx')

    parameters = model.get_parameters()
    index_parameters = len(model.get_baseline_sample())
    parameter_values = model.table.iloc[:, :index_parameters].copy()

    for index_TEA, m in enumerate(models.metrics):
        name = m.name
        if ('GWP' in name) or ('FEC' in name) or name.startswith('CI '):
            break
    index_TEA = index_parameters + index_TEA
    TEA_results = model.table.iloc[:, index_parameters:index_TEA].copy()
    TEA_percentiles = TEA_results.quantile(q=percentiles)
    LCA_results = model.table.iloc[:, index_TEA:].copy()
    LCA_percentiles = LCA_results.quantile(q=percentiles)

    table = model.table
    model.table = model.table.dropna()
    spearman_results = model.spearman()
    spearman_results.columns = pd.Index(
        [m.name_with_units for m in model.metrics]
    )
    model.table = table

    probabilities = {}
    for j in range(index_parameters):
        p = parameters[j]
        p_values = parameter_values.iloc[:, 2 * j]
        probabilities[p.name] = p.distribution.cdf(p_values)
        parameter_values.insert(
            loc=2 * j + 1,
            column=(parameter_values.iloc[:, 2 * j].name[0], 'Probability'),
            value=probabilities[p.name],
            allow_duplicates=True,
        )

    with pd.ExcelWriter(file_to_save + '_' + mode + '_1_full_evaluation.xlsx') as writer:
        parameter_values.to_excel(writer, sheet_name='Parameters')
        TEA_results.to_excel(writer, sheet_name='TEA results')
        TEA_percentiles.to_excel(writer, sheet_name='TEA percentiles')
        LCA_results.to_excel(writer, sheet_name='LCA results')
        LCA_percentiles.to_excel(writer, sheet_name='LCA percentiles')
        spearman_results.to_excel(writer, sheet_name='Spearman')
        model.table.to_excel(writer, sheet_name='Raw data')

    results_dict['Uncertainty']['MPSP'][mode] = model.table.Biorefinery[
        'Minimum selling price [$/GGE]'
    ]
    results_dict['Uncertainty']['CI'][mode] = model.table.Biorefinery[CI_TOTAL_COL]
    results_dict['Uncertainty']['CI_Hybrid'][mode] = model.table.Biorefinery[CI_HYBRID_COL]
    results_dict['Uncertainty']['CI_Displacement'][mode] = model.table.Biorefinery[CI_DISP_COL]
    results_dict['Uncertainty']['CI_Mass'][mode] = model.table.Biorefinery[CI_MASS_COL]
    results_dict['Uncertainty']['CI_Energy'][mode] = model.table.Biorefinery[CI_ENERGY_COL]
    results_dict['Uncertainty']['CI_Economic'][mode] = model.table.Biorefinery[CI_ECON_COL]
    results_dict['Uncertainty']['Yield'][mode] = model.table.Biorefinery[
        'Product yield [10^6 kg/yr]'
    ]
    results_dict['Uncertainty']['FEC'][mode] = model.table.Biorefinery[
        'Total FEC [MJ/kg]'
    ]

    df_rho, df_p = model.spearman_r()
    results_dict['Sensitivity']['Spearman']['MPSP'][mode] = df_rho[
        'Biorefinery', 'Minimum selling price [$/GGE]'
    ]
    results_dict['Sensitivity']['Spearman']['CI'][mode] = df_rho[
        'Biorefinery', CI_TOTAL_COL
    ]
    results_dict['Sensitivity']['Spearman']['CI_Hybrid'][mode] = df_rho[
        'Biorefinery', CI_HYBRID_COL
    ]
    results_dict['Sensitivity']['Spearman']['CI_Displacement'][mode] = df_rho[
        'Biorefinery', CI_DISP_COL
    ]
    results_dict['Sensitivity']['Spearman']['CI_Mass'][mode] = df_rho[
        'Biorefinery', CI_MASS_COL
    ]
    results_dict['Sensitivity']['Spearman']['CI_Economic'][mode] = df_rho[
        'Biorefinery', CI_ECON_COL
    ]
    results_dict['Sensitivity']['Spearman']['Yield'][mode] = df_rho[
        'Biorefinery', 'Product yield [10^6 kg/yr]'
    ]
    results_dict['Sensitivity']['Spearman']['FEC'][mode] = df_rho[
        'Biorefinery', 'Total FEC [MJ/kg]'
    ]

# %% Refresh plot baselines from Metric at baseline sample (BEFORE NaN fill)
_base = np.asarray(model.get_baseline_sample(), dtype=float)
_s = model(_base)


def _metric_at_baseline(substr):
    for key in _s.index:
        if substr.lower() in str(key).lower():
            return float(_s[key])
    raise KeyError(f'No metric containing: {substr!r}. Keys: {list(_s.index)}')


for mode in modes:
    results_dict['Baseline']['MPSP'][mode] = _metric_at_baseline(
        'Minimum selling price [$/GGE]'
    )
    results_dict['Baseline']['CI_Hybrid'][mode] = _metric_at_baseline(
        'CI hybrid'
    )
    results_dict['Baseline']['CI_Displacement'][mode] = _metric_at_baseline(
        'CI full displacement'
    )
    results_dict['Baseline']['CI_Mass'][mode] = _metric_at_baseline(
        'CI mass allocation'
    )
    results_dict['Baseline']['CI_Energy'][mode] = _metric_at_baseline(
        'CI energy allocation'
    )
    results_dict['Baseline']['CI_Economic'][mode] = _metric_at_baseline(
        'CI economic allocation'
    )
    results_dict['Baseline']['CI'][mode] = _metric_at_baseline('Total CI')
    results_dict['Baseline']['Yield'][mode] = _metric_at_baseline('Product yield')
    results_dict['Baseline']['FEC'][mode] = _metric_at_baseline('Total FEC')
#     results_dict['Baseline']['MPSP'][mode] = models.get_MSP_GGE()  # or your MSP getter
#     results_dict['Baseline']['CI_Hybrid'][mode] = models.get_CI_hybrid_gMJ()
#     results_dict['Baseline']['CI_Displacement'][mode] = models.get_CI_displacement_gMJ()
#     results_dict['Baseline']['CI_Mass'][mode] = models.get_CI_mass_gMJ()
#     results_dict['Baseline']['CI_Energy'][mode] = models.get_CI_energy_gMJ()
#     results_dict['Baseline']['CI_Economic'][mode] = models.get_CI_economic_gMJ()
#     results_dict['Baseline']['CI'][mode] = models.get_GWP_gMJ()
#     results_dict['Baseline']['Yield'][mode] = models.get_yield()
# results_dict['Baseline']['FEC'][mode] = models.get_...  # your Total FEC getter

print('Plot baselines refreshed:')
for mode in modes:
    print(' ', mode,
          'hybrid', results_dict['Baseline']['CI_Hybrid'][mode],
          'disp', results_dict['Baseline']['CI_Displacement'][mode],
          'energy', results_dict['Baseline']['CI_Energy'][mode],
          'econ', results_dict['Baseline']['CI_Economic'][mode])

# %% Clean up NaN
metrics_list = [
    'MPSP', 'CI', 'FEC', 'Yield',
    'CI_Hybrid', 'CI_Displacement', 'CI_Mass', 'CI_Energy', 'CI_Economic',
]
tot_NaN_vals_dict = results_dict['Errors'] = {
    metric: {mode: 0 for mode in modes} for metric in metrics_list
}
for mode in modes:
    for metric in metrics_list:
        median_val = results_dict['Baseline'][metric][mode]
        series = results_dict['Uncertainty'][metric][mode]
        for i in range(len(series)):
            val = series.iloc[i] if hasattr(series, 'iloc') else series[i]
            if np.isnan(val):
                if hasattr(series, 'iloc'):
                    series.iloc[i] = median_val
                else:
                    series[i] = median_val
                tot_NaN_vals_dict[metric][mode] += 1

# %% Plots — Guest Group / CABBI figure standards
def _cabbi_hex(color):
    return '#{:02x}{:02x}{:02x}'.format(
        *np.rint(np.asarray(color) * 255).astype(int)
    )


GUEST = {
    'Green': '#79BF82',
    'Blue': '#60C1CF',
    'Orange': '#F98F60',
    'Dark Green': '#4D7E53',
    'Dark Blue': '#35767F',
    'Dark Orange': '#A75F3E',
    'Purple': '#A280B9',
    'Yellow': '#F3C354',
}
GUEST_TEA = '#A97802'

plt.rcParams.update({
    'font.family': 'Arial',
    'font.size': 12,
    'axes.labelsize': 14,
    'xtick.labelsize': 12,
    'ytick.labelsize': 12,
    'legend.fontsize': 12,
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Arial',
    'mathtext.it': 'Arial:italic',
    'mathtext.bf': 'Arial:bold',
})

MPSP_units = r'$\mathrm{\$}\!\cdot\!\mathrm{GGE}^{-1}$'
MPSP_L_units = r'$\mathrm{\$}\!\cdot\!\mathrm{L}^{-1}$'
GWP_units = r'$\mathrm{g\,CO}_{2}\mathrm{e}\!\cdot\!\mathrm{MJ}^{-1}$'
FEC_units = r'$\mathrm{MJ}\!\cdot\!\mathrm{kg}^{-1}$'

BOX_KW = dict(
    n_minor_ticks=4,
    default_fontsize=12,
    ylabel_fontsize=14,
    yticks_fontsize=12,
    xticks_fontsize=12,
    dpi=600,
    save_file=True,
)


def _add_figure_note(fig, note, y=0.02):
    fig.text(
        0.5, y, note, ha='center', va='bottom', fontsize=8,
        color=_cabbi_hex(CABBI_colors.black.RGBn), wrap=True,
    )
    fig.subplots_adjust(bottom=0.18)


def _finish_box(fig_axs, filename, note):
    fig, axs = fig_axs
    ax = axs[0] if hasattr(axs, '__getitem__') else axs
    ax.tick_params(axis='x', which='both', top=True, direction='in', length=4)
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    _add_figure_note(fig, note)
    fig.set_size_inches(min(fig.get_figwidth(), 7.0), min(fig.get_figheight(), 10.0))
    fig.savefig(filename + '.png', dpi=600, bbox_inches='tight', facecolor='white')
    plt.close(fig)


scenario_name_labels = ['agile year']
NOTE_UA = (
    'boxes: 5th–95th percentiles; white marker = baseline; '
    f'N = {N_simulations_per_mode} Monte Carlo samples (agile year).'
)
mode0 = modes[0]

# --- MPSP $/GGE ---
def get_small_range(num, offset=0.15):
    return (num - offset, num + offset)
market_L_range = (1.82, 2.43)  # https://www.globalair.com/fuel-prices/ 9-12 $/gallon
LHV_kJ_per_kg = float(SAF.LHV) / float(SAF.F_mass)

# market_SAF_range = (market_GGE * 0.98, market_GGE * 1.02)  # or your real (lo, hi)

from_L = lambda L: (L / 0.78) * kJ_per_GGE / LHV_kJ_per_kg
market_GGE_range = (from_L(market_L_range[0]), from_L(market_L_range[1]))
soy_SAF_CIs = [29.0, 42.3]    # b1, b2
jet_fuel_CIs = [89.0, 95.0]   # f1, f2
fig_axs = contourplots.box_and_whiskers_plot(
    uncertainty_data=[results_dict['Uncertainty']['MPSP'][mode0]],
    baseline_values=[results_dict['Baseline']['MPSP'][mode0]],
    baseline_marker_shapes=['p'],
    baseline_marker_sizes=[10],
    baseline_locations=[1],
    baseline_marker_colors=['w'],
    boxcolor=GUEST_TEA,
   ranges_for_comparison=[market_GGE_range],
ranges_for_comparison_colors=['#646464'],
    values_for_comparison=[],
    show_x_ticks=True,
    x_tick_labels=scenario_name_labels,
    x_tick_wrap_width=10,
    y_label='MPSP',
    y_units=MPSP_units,
    y_ticks=np.arange(-20, 20, 4),
    fig_height=5.0,
    fig_width=3.0,
    box_width=0.65,
    filename=file_to_save + '_uncertainty_MPSP',
    **BOX_KW,
)
fig, axs = fig_axs
ax = axs[0] if hasattr(axs, '__getitem__') else axs
mid = 0.5 * (market_GGE_range[0] + market_GGE_range[1])
ax.text(0.5, mid, 'market price range', ha='center', va='center',
        fontsize=9, style='italic', color='white',
        transform=ax.get_yaxis_transform())
# _finish_box(fig_axs, file_to_save + '_uncertainty_MPSP', NOTE_UA)

# --- MPSP $/L ---
LHV_kJ_per_kg = float(SAF.LHV) / float(SAF.F_mass)
to_L = lambda gge: (gge * LHV_kJ_per_kg / kJ_per_GGE) * 0.78
series_mpsp = results_dict['Uncertainty']['MPSP'][mode0]
MPSP_L_uncertainty = [
    series_mpsp.apply(to_L) if hasattr(series_mpsp, 'apply')
    else [to_L(v) for v in series_mpsp]
]


fig_axs = contourplots.box_and_whiskers_plot(
    uncertainty_data=MPSP_L_uncertainty,
    baseline_values=[to_L(results_dict['Baseline']['MPSP'][mode0])],
    baseline_marker_shapes=['p'],
    baseline_marker_sizes=[10],
    baseline_locations=[1],
    baseline_marker_colors=['w'],
    boxcolor=GUEST_TEA,
   ranges_for_comparison=[market_L_range],
    ranges_for_comparison_colors=['#646464'],
    values_for_comparison=[],
    show_x_ticks=True,
    x_tick_labels=scenario_name_labels,
    x_tick_wrap_width=10,
    y_label='MPSP',
    y_units=MPSP_L_units,
    y_ticks=np.arange(-10, 10, 2),
    fig_height=5.0,
    fig_width=3.0,
    box_width=0.65,
    filename=file_to_save + '_uncertainty_MPSP_per_L',
    **BOX_KW,
)
fig, axs = fig_axs
ax = axs[0] if hasattr(axs, '__getitem__') else axs
mid_L = 0.5 * (market_L_range[0] + market_L_range[1])
ax.text(0.5, mid_L, 'market price range', ha='center', va='center',
        fontsize=9, style='italic', color='white',
        transform=ax.get_yaxis_transform())
           
# _finish_box(fig_axs, file_to_save + '_uncertainty_MPSP_per_L', NOTE_UA)

# --- Total CI ---
fig_axs = contourplots.box_and_whiskers_plot(
    uncertainty_data=[results_dict['Uncertainty']['CI'][mode0]],
    baseline_values=[results_dict['Baseline']['CI'][mode0]],
    baseline_marker_shapes=['p'],
    baseline_marker_sizes=[10],
    baseline_locations=[1],
    baseline_marker_colors=['w'],
    boxcolor=GUEST['Dark Green'],
    ranges_for_comparison=[],
    ranges_for_comparison_colors=[],
    values_for_comparison=[],
    show_x_ticks=True,
    x_tick_labels=scenario_name_labels,
    x_tick_wrap_width=10,
    y_label='CI',
    y_units=GWP_units,
    y_ticks=np.arange(0, 250, 50),
    fig_height=5.5,
    fig_width=3.0,
    box_width=0.65,
    filename=file_to_save + '_uncertainty_CI',
    **BOX_KW,
)
# _finish_box(fig_axs, file_to_save + '_uncertainty_CI', NOTE_UA)

# --- CI methods (single figure) ---
ci_methods = ['CI_Hybrid', 'CI_Displacement', 'CI_Energy', 'CI_Economic']
fig_axs = contourplots.box_and_whiskers_plot(
    uncertainty_data=[results_dict['Uncertainty'][k][mode0] for k in ci_methods],
    baseline_values=[results_dict['Baseline'][k][mode0] for k in ci_methods],
    baseline_locations=[1, 2, 3, 4],
    baseline_marker_shapes=['D'] * 4,
    baseline_marker_sizes=[10] * 4,
    baseline_marker_colors=['w'] * 4,
    boxcolor=GUEST['Dark Green'],
    ranges_for_comparison=[get_small_range(i) for i in soy_SAF_CIs + jet_fuel_CIs],
ranges_for_comparison_colors=['#c0c1c2', '#c0c1c2', '#646464', '#646464'],
    x_tick_labels=[
        'hybrid',
        'displacement',
        'energy\nallocation',
        'economic\nallocation',
    ],
    show_x_ticks=True,
    x_tick_wrap_width=12,
    y_label='CI',
    y_units=GWP_units,
    y_ticks=list(np.arange(-500, 200, 50)),
    fig_height=7.0,
    fig_width=7.0,
    box_width=0.55,
    filename=file_to_save + '_uncertainty_CI_methods',
    **BOX_KW,
)
fig, axs = fig_axs
ax = axs[0] if hasattr(axs, '__getitem__') else axs
for val, lab in zip(soy_SAF_CIs + jet_fuel_CIs,
                    [r'$b_1$', r'$b_2$', r'$f_1$', r'$f_2$']):
    ax.text(1.02, val, lab, transform=ax.get_yaxis_transform(),
            ha='left', va='center', fontsize=10)
fig.savefig(file_to_save + '_uncertainty_CI_methods.png', dpi=600,
            bbox_inches='tight', facecolor='white')
# _finish_box(
#     fig_axs,
#     file_to_save + '_uncertainty_CI_methods',
#     'hybrid: protein SPI credit + energy among fuels; '
#     'displacement: protein + fuel credits; '
#     'energy/economic: allocation of total GWP (no displacement). '
#     + NOTE_UA,
# )

# --- GWP / FEC stacked bars ---
temp_GWP_breakdown_dict = results_dict['Baseline']['GWP Breakdown'][mode0]
df_GWP_breakdown = pd.DataFrame(
    [100 * v for v in temp_GWP_breakdown_dict.values()],
    index=list(temp_GWP_breakdown_dict.keys()),
)
contourplots.stacked_bar_plot(
    dataframe=df_GWP_breakdown,
    y_ticks=[0, 20, 40, 60, 80, 100],
    y_label='CI breakdown',
    y_units='%',
    colors=[GUEST['Green'], GUEST['Dark Green'], '#607429'],
    hatch_patterns=('\\', '//', 'x', '|'),
    filename=file_to_save + 'CI_breakdown_stacked_bar_plot',
    fig_width=2.5,
    fig_height=6.0,
)

temp_FEC_breakdown_dict = results_dict['Baseline']['FEC Breakdown'][mode0]
df_FEC_breakdown = pd.DataFrame(
    [100 * v for v in temp_FEC_breakdown_dict.values()],
    index=list(temp_FEC_breakdown_dict.keys()),
)
contourplots.stacked_bar_plot(
    dataframe=df_FEC_breakdown,
    y_ticks=[0, 25, 50, 75, 100],
    y_label='FEC breakdown',
    y_units='%',
    colors=[GUEST['Orange'], GUEST['Dark Orange'], GUEST['Yellow']],
    hatch_patterns=('\\', '//', 'x', '|'),
    filename=file_to_save + 'FEC_breakdown_stacked_bar_plot',
    fig_width=2.5,
    fig_height=6.0,
)

# --- Spearman ---
os.chdir(covercress_results_filepath)
plt.rcParams['font.sans-serif'] = 'Arial'
plt.rcParams['font.size'] = 12
bst_plots = bst.plots
rho = r'$\rho$'
index = [
    textwrap.fill(p.element_name + ': ' + p.name, width=18)
    for p in model.parameters
]
h = min(10.0, max(4.0, len(index) * 0.28))


def _save_spearman(fig_tup, fname, note):
    fig = fig_tup[0]
    fig.set_size_inches(7.0, h)
    fig.text(0.5, 0.01, note, ha='center', va='bottom', fontsize=8)
    fig.savefig(fname, dpi=600, bbox_inches='tight', facecolor='white')


fig = bst_plots.plot_spearman_1d(
    results_dict['Sensitivity']['Spearman']['MPSP'][mode0],
    index=index,
    name='MPSP [' + MPSP_units + ']',
    color=GUEST_TEA,
    xlabel="Spearman's " + rho + ' with MPSP',
)
_save_spearman(fig, mode0 + 'MPSP-Spearman.png', NOTE_UA)

fig = bst_plots.plot_spearman_1d(
    results_dict['Sensitivity']['Spearman']['CI_Hybrid'][mode0],
    index=index,
    name='CI hybrid [' + GWP_units + ']',
    color=GUEST['Dark Green'],
    xlabel="Spearman's " + rho + ' with CI hybrid',
)
_save_spearman(fig, mode0 + 'CI_Hybrid-Spearman.png', NOTE_UA)

fig = bst_plots.plot_spearman_1d(
    results_dict['Sensitivity']['Spearman']['CI'][mode0],
    index=index,
    name='total CI [' + GWP_units + ']',
    color='#607429',
    xlabel="Spearman's " + rho + ' with CI',
)
_save_spearman(fig, mode0 + 'GWP-Spearman.png', NOTE_UA)

timer.toc()
print('\nDone.')
print('Allocation CI metric columns:')
print(' ', CI_HYBRID_COL)
print(' ', CI_DISP_COL)
print(' ', CI_MASS_COL)
print(' ', CI_ENERGY_COL)
print(' ', CI_ECON_COL)