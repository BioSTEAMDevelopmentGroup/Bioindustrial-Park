#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Feb 14 11:17:43 2026

@author: princyk2
"""

"""
# Bioindustrial-Park: BioSTEAM's Premier Biorefinery Models and Results
# Copyright (C) 2021-, Sarang Bhagwat <sarangb2@illinois.edu>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.

This module is a modified implementation of modules from the following:
[1]	Bhagwat et al., Sustainable Production of Acrylic Acid via 3-Hydroxypropionic Acid from Lignocellulosic Biomass. ACS Sustainable Chem. Eng. 2021, 9 (49), 16659–16669. https://doi.org/10.1021/acssuschemeng.1c05441
[2]	Li et al., Sustainable Lactic Acid Production from Lignocellulosic Biomass. ACS Sustainable Chem. Eng. 2021, 9 (3), 1341–1351. https://doi.org/10.1021/acssuschemeng.0c08055
[3]	Cortes-Peña et al., BioSTEAM: A Fast and Flexible Platform for the Design, Simulation, and Techno-Economic Analysis of Biorefineries under Uncertainty. ACS Sustainable Chem. Eng. 2020, 8 (8), 3302–3310. https://doi.org/10.1021/acssuschemeng.9b07040

"""

from warnings import filterwarnings
filterwarnings('ignore')
import numpy as np

# NumPy 2.0 compatibility fix: chaospy uses np.asfarray which was removed
# This workaround adds it back for compatibility
# Note: patching np.asfarray also patches numpy.asfarray since they're the same module
if not hasattr(np, 'asfarray'):
    def asfarray(a, dtype=np.float64):
        return np.asarray(a, dtype=dtype)
    np.asfarray = asfarray

import pandas as pd
import biosteam as bst
import thermosteam as tmo

import contourplots
print('\n\nLoading system ...')
# from biorefineries
# from biorefineries import succinic
from biorefineries import succinic_upgraded
from biorefineries.succinic_upgraded.models_upgraded import model
# models = succinic_upgraded.get_models()
#TODO  check this later--> models = succinic_upgraded.models_dextrose changed the line succinic_upgradedget_models()
models = succinic_upgraded.models_upgraded
# from . import models
#from biosteam.utils import TicToc
#TODO TicTco does not exist in the utils

import time

class Timer:
    def __init__(self):
        self.start_time = None

    def tic(self):
        self.start_time = time.perf_counter()

    def toc(self):
        if self.start_time is None:
            print("Timer has not been started with tic()")
            return
        elapsed = time.perf_counter() - self.start_time
        print(f"Elapsed time: {elapsed:.2f} seconds")
        return elapsed

# # Usage:
# timer = Timer()
# timer.tic()
# # ... your code ...

print('\nLoaded system.')
from datetime import datetime

import os

chdir = os.chdir
succinic_filepath = succinic_upgraded.__file__.replace('/__init__.py', '')
succinic_results_filepath = succinic_filepath + '/analyses/results/'
model = models.succinic_model

system = succinic_sys_new = models.succinic_sys_new
spec = models.spec
unit_groups = models.unit_groups

tea = models.succinic_tea
lca = models.succinic_LCA
get_adjusted_MSP = models.get_adjusted_MSP
# TODO: Yield, titer, succinic yield (g/g) getters — for uncertainty results output
get_yield = models.get_yield
get_titer = models.get_titer
get_succinic_yield_gg = models.get_succinic_yield_gg

# %% 

N_simulations_per_mode = 5000# 2000

percentiles = [0, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 1]

notification_interval = 10

# TODO: Yield, Titer, Yield_gg added to results_dict for uncertainty results output
results_dict = {'Baseline':{'MPSP':{}, 'GWP100a':{}, 'FEC':{}, 'Yield':{}, 'Titer':{}, 'Yield_gg':{},
                            'GWP Breakdown':{}, 'FEC Breakdown':{},},
                'Uncertainty':{'MPSP':{}, 'GWP100a':{}, 'FEC':{}, 'Yield':{}, 'Titer':{}, 'Yield_gg':{}},
                'Sensitivity':{'Spearman':{'MPSP':{}, 'GWP100a':{}, 'FEC':{}, 'Yield':{}, 'Titer':{}, 'Yield_gg':{}}},}

modes = [
            #  'lab_batch',
            # 'lab_fed-batch', 
            # 'pilot_batch',
            'pilot_scale'
         ]

parameter_distributions_filenames = [
                                    # 'parameter-distributions_lab-scale_batch.xlsx',
                                    # 'parameter-distributions_lab-scale_fed-batch.xlsx',
                                    # 'parameter-distributions_pilot-scale_batch.xlsx',
                                    'parameter-distributions_pilot-scale_batch_upgraded_dextrose_28MT_20.xlsx',
                                    ]

#%%
timer = Timer()
timer.tic()




# timer = TicToc('timer')
# timer.tic()
# Set seed to make sure each time the same set of random numbers will be used
np.random.seed(3221) # 3221


for i in range(len(modes)):
    # ## Change working directory to biorefineries\\succinic
    # chdir(succinic.__file__.replace('\\__init__.py', ''))
    # ##
    mode = modes[i]
    parameter_distributions_filename = succinic_filepath+\
        '/analyses/parameter_distributions/'+parameter_distributions_filenames[i]
    print(f'\n\nLoading parameter distributions ({mode}) ...')
    model.parameters = ()
    model.load_parameter_distributions(parameter_distributions_filename, models.namespace_dict)
    print(f'\nLoaded parameter distributions ({mode}).')
    
    parameters = model.get_parameters()
        
    print('\n\nLoading samples ...')
    samples = model.sample(N=N_simulations_per_mode, rule='L')
    model.load_samples(samples)
    print('\nLoaded samples.')
    
    # ## Change working directory to biorefineries\\succinic\\analyses\\results
    # chdir(succinic.__file__.replace('\\__init__.py', '')+'\\analyses\\results')
    # ##
    
    model.exception_hook = 'warn'
    print('\n\nSimulating baseline ...')
    baseline_initial = model.metrics_at_baseline()
    baseline = pd.DataFrame(data=np.array([[i for i in baseline_initial.values],]), 
                            columns=baseline_initial.keys())
    
    results_dict['Baseline']['MPSP'][mode] = get_adjusted_MSP()
    results_dict['Baseline']['GWP100a'][mode] = tot_GWP = lca.GWP
    results_dict['Baseline']['FEC'][mode] = tot_FEC = lca.FEC
    # TODO: Baseline Yield, Titer, Yield_gg — for uncertainty results output
    results_dict['Baseline']['Yield'][mode] = get_yield()
    results_dict['Baseline']['Titer'][mode] = get_titer()
    results_dict['Baseline']['Yield_gg'][mode] = get_succinic_yield_gg()

    material_GWP_breakdown = lca.material_GWP_breakdown
    
    results_dict['Baseline']['GWP Breakdown'][mode] = {
        'feedstock*': lca.FGHTP_GWP,
        'Lime': material_GWP_breakdown['CalciumDihydroxide'],
        'magnesium chloride hexahydrate': material_GWP_breakdown['MagnesiumChlorideHexahydrate'],
        'zinc sulfate heptahydrate': material_GWP_breakdown['Zinc Sulfate Heptahydrate'],
        'corn steep liquor': material_GWP_breakdown['CSL'],
        'other materials': material_GWP_breakdown['MEA'],#+ material_GWP_breakdown['H3PO4'],
        'NaOH': material_GWP_breakdown['NaOH'],
        'natural gas\n(for steam generation)': lca.natural_gas_GWP,
        'natural gas\n(product drying)': material_GWP_breakdown['CH4'],
        'net electricity': lca.net_electricity_GWP,
        'direct non-biogenic\nemissions': lca.direct_emissions_GWP,
        'Activated carbon': material_GWP_breakdown['ActivatedCarbon'],
      
        }   
#TODO lca.ng_GWt o lca.natural_gas_GWP,
    tot_positive_GWP = sum([v for v in results_dict['Baseline']['GWP Breakdown'][mode].values() if v>0])
    for k, v in results_dict['Baseline']['GWP Breakdown'][mode].items():
        results_dict['Baseline']['GWP Breakdown'][mode][k] = v/tot_positive_GWP
      
    
    material_FEC_breakdown = lca.material_FEC_breakdown
    
    results_dict['Baseline']['FEC Breakdown'][mode] = {
        'feedstock': lca.feedstock_FEC,
        'Lime': material_FEC_breakdown['CalciumDihydroxide'],
        # 'sulfuric acid': material_FEC_breakdown['H2SO4'],
        # 'ammonium sulfate': material_FEC_breakdown['DiammoniumSulfate'],
        # 'magnesium sulfate': material_FEC_breakdown['MagnesiumSulfate'],
        'magnesium chloride hexahydrate': material_FEC_breakdown['MagnesiumChlorideHexahydrate'],
        'zinc sulfate heptahydrate': material_FEC_breakdown['Zinc Sulfate Heptahydrate'],
        'ActivatedCarbon':material_FEC_breakdown['ActivatedCarbon'],
        'corn steep liquor': material_FEC_breakdown['CSL'],
        'other materials': material_FEC_breakdown['MEA'] ,# + material_FEC_breakdown['H3PO4'],
        'NaOH': material_FEC_breakdown['NaOH'],
        'natural gas\n(for steam generation)': lca.natural_gas_GWP,
        'natural gas\n(for product drying)': material_FEC_breakdown['CH4'],
        'net electricity': lca.net_electricity_FEC,
        
        }
##TODO lca.ng_GWt o lca.natural_gas_GWP, and also removed H3PO4
    tot_positive_FEC = sum([v for v in results_dict['Baseline']['FEC Breakdown'][mode].values() if v>0])
    for k, v in results_dict['Baseline']['FEC Breakdown'][mode].items():
        results_dict['Baseline']['FEC Breakdown'][mode][k] = v/tot_positive_FEC
    
    if spec.reactor.base_neutralizes_product: # sulfuric acid for acidulation
        results_dict['Baseline']['GWP Breakdown'][mode]['sulfuric acid'] = material_GWP_breakdown['H2SO4']
        results_dict['Baseline']['FEC Breakdown'][mode]['sulfuric acid'] = material_FEC_breakdown['H2SO4']
        
        
    print(f"\nSimulated baseline. MPSP = ${round(results_dict['Baseline']['MPSP'][mode],2)}/kg.")
    print('\n\nEvaluating ...')
    model.evaluate(notify=notification_interval, autoload=None, autosave=None, file=None)
    print('\nFinished evaluation.')
    
    # Baseline results
    print('\n\nRe-simulating baseline ...')
    baseline_end = model.metrics_at_baseline()# creates a dictionry for baseline end values
    print(f"\nRe-simulated baseline. MPSP = ${round(results_dict['Baseline']['MPSP'][mode],2)}/kg.")
    dateTimeObj = datetime.now()
    minute = '0' + str(dateTimeObj.minute) if len(str(dateTimeObj.minute))==1 else str(dateTimeObj.minute)
    file_to_save = succinic_results_filepath+\
        '_succinic_%s.%s.%s-%s.%s'%(dateTimeObj.year, dateTimeObj.month, dateTimeObj.day, dateTimeObj.hour, minute)\
        + '_' + str(N_simulations_per_mode) + 'sims'
    
    # # baseline = baseline.append(baseline_end, ignore_index=True)
    # baseline_end = pd.DataFrame(baseline_end)
    # baseline = pd.concat([baseline, baseline_end], 
    #                       ignore_index=True,
    #                      )
    #TODO build dataframe for end baseline & append the two rows (dataframe doesnt have append so used concatenation)
    baseline_end_df=pd.DataFrame(data=[list(baseline_end.values)],columns=baseline_end.keys()) #convert dict of -baseline_end to dataframe baseline_end_df
    baseline=pd.concat([baseline,baseline_end_df],ignore_index=True) #concatente two rows
    baseline.index = ('initial', 
                       'end',
                      )
    baseline.to_excel(file_to_save+'_'+mode+'_0_baseline.xlsx')
    
    # Parameters
    parameters = model.get_parameters()
    index_parameters = len(model.get_baseline_sample())
    parameter_values = model.table.iloc[:, :index_parameters].copy()


    # timer.toc()
    #%%
    
    # TEA results
    for index_TEA, i in enumerate(models.metrics):
        if i.element == 'LCA': break
    index_TEA = index_parameters + index_TEA
    TEA_results = model.table.iloc[:, index_parameters:index_TEA].copy()
    TEA_percentiles = TEA_results.quantile(q=percentiles)
    
    # LCA_results
    LCA_results = \
        model.table.iloc[:, index_TEA::].copy()
    LCA_percentiles = LCA_results.quantile(q=percentiles)
    
    # # Spearman's rank correlation
    
    table = model.table
    
    model.table = model.table.dropna()
    
    spearman_results = model.spearman()
    spearman_results.columns = pd.Index([i.name_with_units for i in model.metrics])
    
    model.table = table
    
    # Calculate the cumulative probabilitie of each parameter
    probabilities = {}
    for i in range(index_parameters):
        p = parameters[i]
        p_values = parameter_values.iloc[:, 2*i]
        probabilities[p.name] = p.distribution.cdf(p_values)
        parameter_values.insert(loc=2*i+1, 
                          column=(parameter_values.iloc[:, 2*i].name[0], 'Probability'), 
                          value=probabilities[p.name],
                          allow_duplicates=True)
    
    run_number = samples.shape[0]
    
    
    #%%
    '''Output to Excel'''
    with pd.ExcelWriter(file_to_save+'_'+mode+'_1_full_evaluation.xlsx') as writer:
        parameter_values.to_excel(writer, sheet_name='Parameters')
        TEA_results.to_excel(writer, sheet_name='TEA results')
        TEA_percentiles.to_excel(writer, sheet_name='TEA percentiles')
        LCA_results.to_excel(writer, sheet_name='LCA results')
        LCA_percentiles.to_excel(writer, sheet_name='LCA percentiles')
        spearman_results.to_excel(writer, sheet_name='Spearman')
        # one_p_df.to_excel(writer, sheet_name='One-parameter')
        model.table.to_excel(writer, sheet_name='Raw data')
    
    
    results_dict['Uncertainty']['MPSP'][mode] = model.table.Biorefinery['Adjusted minimum selling price [$/kg]']
    results_dict['Uncertainty']['GWP100a'][mode] = model.table.Biorefinery['Total gwp100a [kg-CO2-eq/kg]']
    results_dict['Uncertainty']['FEC'][mode] = model.table.Biorefinery['Total FEC [MJ/kg]']
    results_dict['Uncertainty']['Yield'][mode] = model.table.Biorefinery['Product yield [10^6 kg/yr]']
    results_dict['Uncertainty']['Titer'][mode] = model.table.Biorefinery['Product titer [g/L]']
    results_dict['Uncertainty']['Yield_gg'][mode] = model.table.Biorefinery['Succinic yield [g/g]']

    df_rho, df_p = model.spearman_r()

    results_dict['Sensitivity']['Spearman']['MPSP'][mode] = df_rho['Biorefinery', 'Adjusted minimum selling price [$/kg]']
    results_dict['Sensitivity']['Spearman']['GWP100a'][mode] = df_rho['Biorefinery', 'Total gwp100a [kg-CO2-eq/kg]']
    results_dict['Sensitivity']['Spearman']['FEC'][mode] = df_rho['Biorefinery', 'Total FEC [MJ/kg]']
    # TODO: Sensitivity Spearman Yield, Titer, Yield_gg — for uncertainty results output
    results_dict['Sensitivity']['Spearman']['Yield'][mode] = df_rho['Biorefinery', 'Product yield [10^6 kg/yr]']
    results_dict['Sensitivity']['Spearman']['Titer'][mode] = df_rho['Biorefinery', 'Product titer [g/L]']
    results_dict['Sensitivity']['Spearman']['Yield_gg'][mode] = df_rho['Biorefinery', 'Succinic yield [g/g]']

#%% Clean up NaN values for plotting
# TODO: Yield, Titer, Yield_gg in metrics and baseline fill for NaN — for uncertainty results output
metrics = ['MPSP', 'GWP100a', 'FEC', 'Yield', 'Titer', 'Yield_gg']
tot_NaN_vals_dict = results_dict['Errors'] = {metric: {mode: 0 for mode in modes} for metric in metrics}
median_fill_fixed = {'MPSP': 1.5, 'GWP100a': 1.5, 'FEC': 1.5}
for mode in modes:
    for metric in metrics:
        median_val = median_fill_fixed.get(metric) or results_dict['Baseline'][metric][mode]
        for i in range(len(results_dict['Uncertainty'][metric][mode])):
            if np.isnan(results_dict['Uncertainty'][metric][mode][i]):
                results_dict['Uncertainty'][metric][mode][i] = median_val
                tot_NaN_vals_dict[metric][mode] += 1
                
# %% Plots
import contourplots

MPSP_units = r"$\mathbf{\$}\cdot\mathbf{kg}^{-1}$"
GWP_units = r"$\mathbf{kg}$"+" "+ r"$\mathbf{CO}_{2}\mathbf{-eq.}\cdot\mathbf{kg}^{-1}$"
FEC_units = r"$\mathbf{MJ}\cdot\mathbf{kg}^{-1}$"
#%% Uncertainty

scenario_name_labels = [#Lab. batch', 
                        #'Lab. fed-batch', 
                        #'Pilot batch',
                        'Pilot scale']

def get_small_range(num, offset):
    return(num-offset, num+offset)
#%% MPSP
from matplotlib.patches import Patch
from matplotlib import patheffects as pe
MPSP_uncertainty = [
                    results_dict['Uncertainty']['MPSP'][modes[0]],
                    #results_dict['Uncertainty']['MPSP'][modes[1]],
                    #results_dict['Uncertainty']['MPSP'][modes[2]],
                    #results_dict['Uncertainty']['MPSP'][modes[3]],
                    ]
market_range = (2.53, 2.89)
biobased_lit_MPSP_range = (1.08, 3.63)

fig, axs=contourplots.box_and_whiskers_plot(uncertainty_data=MPSP_uncertainty, 
                          baseline_values=[results_dict['Baseline']['MPSP'][mode] for mode in modes],
                          #baseline_marker_shapes=["p", "s", "D"],
                          baseline_marker_shapes=["p"],
                          baseline_marker_sizes=[10],
                          #baseline_marker_sizes=[10, 6, 6,],
                          baseline_locations=[1],
                          #baseline_locations=[1,2,3],
                          baseline_marker_colors=['w'],
                          # baseline_marker_colors=['w','w','w'],
                          boxcolor="#A97802",
                          ranges_for_comparison=[biobased_lit_MPSP_range, market_range],
                          ranges_for_comparison_colors=['#c0c1c2', '#646464'],
                          values_for_comparison=[],
                          n_minor_ticks=1,
                          show_x_ticks=True,
                          x_tick_labels=scenario_name_labels,
                          x_tick_wrap_width=6,
                          y_label=r"$\mathbf{MPSP}$",
                          y_units=MPSP_units,
                          y_ticks=np.arange(0., 5.5, 0.5),
                          save_file=False,
                          fig_height=4.5,
                          fig_width = 4.,
                          box_width=0.65,
                          filename=file_to_save+'_uncertainty_MPSP',
                          dpi=600,)
ax = axs[0] if isinstance(axs, (list, tuple, np.ndarray)) else axs
bio_y = (biobased_lit_MPSP_range[0] + biobased_lit_MPSP_range[1]) / 2
market_y = (market_range[0] + market_range[1]) / 2
# Put labels INSIDE the axes using axes-x coordinates (< 1)
label_x = 0.32
ax.text(
    label_x, bio_y, 'bio-based\nMPSP range',
    transform=ax.get_yaxis_transform(),   # x in axes coords, y in data coords
    va='center', ha='center',
    color='black',
    fontsize=10, fontweight='bold',
)
ax.text(
    label_x, market_y, 'market price\nrange',
    transform=ax.get_yaxis_transform(),
    va='center', ha='center',
    color='black',
    fontsize=10, fontweight='bold',
)
# Optional: remove legend entirely (matches your 2nd figure better)
# ax.legend(...)
fig.savefig(file_to_save + '_uncertainty_MPSP_square.png',
            dpi=600, bbox_inches='tight')

#%% GWP100a

biobased_GWPs = [1.67,1.83, 2.20, 2.37]
fossilbased_GWPs = [3.27, 3.43, 10.3, 12.1]

GWP_uncertainty = [results_dict['Uncertainty']['GWP100a'][modes[0]],
                    #results_dict['Uncertainty']['GWP100a'][modes[1]],
                    #results_dict['Uncertainty']['GWP100a'][modes[2]],
                    #results_dict['Uncertainty']['GWP100a'][modes[3]]
                    ]


biobased_lit_GWP_values = [1, 2, 3] #!!!
fig, axs = contourplots.box_and_whiskers_plot(uncertainty_data=GWP_uncertainty, 
                          baseline_values=[results_dict['Baseline']['GWP100a'][mode] for mode in modes], 
                          #baseline_marker_shapes=["p", "s", "D"],
                          baseline_marker_shapes=["p"],
                          baseline_marker_sizes=[10],
                          #baseline_marker_sizes=[10, 6, 6,],
                          baseline_locations=[1],
                          #baseline_locations=[1,2,3],
                          baseline_marker_colors=['w'],
                          # baseline_marker_colors=['w','w','w'],
                          boxcolor='#607429',
                          ranges_for_comparison=[get_small_range(i, 0.005) for i in biobased_GWPs+fossilbased_GWPs],
                          ranges_for_comparison_colors=['#c0c1c2' for i in range(len(biobased_GWPs))] +\
                                                       ['#646464' for i in range(len(fossilbased_GWPs))],
                          values_for_comparison=biobased_lit_GWP_values,
                          n_minor_ticks=1,
                          show_x_ticks=True,
                          x_tick_labels=scenario_name_labels,
                          x_tick_wrap_width=6,
                          # y_label=r"$\bfGWP-100a$",
                          y_label=r"$\mathbf{GWP}_{\mathbf{100}}$",
                          y_units=GWP_units,
                          y_ticks=np.arange(0., 14., 1.),
                          save_file=True,
                          fig_height=5.5,
                          fig_width = 3.,
                          box_width=0.65,
                          filename=file_to_save+'_uncertainty_GWP100a',
                          dpi=600,)
ax = axs[0] if isinstance(axs, (list, tuple, np.ndarray)) else axs
label_x_b = 1.01
label_x_f = 1.018
gwp_label_dy = 0.18
gwp_label_dy_b3_f4 = 0.30 #0.34  # extra gap between b₃ (≈2.37) and f₄ (≈3.27)
stroke_kw = dict(linewidth=2.8, foreground='w')

# b₀,b₁ above line (b₀ avoids clipping at bottom); b₂ below; b₃ above with larger offset
gwp_b_label_spec = [
    (0, 1.67, 'below', gwp_label_dy),
    (1, 1.83, 'center', gwp_label_dy),
    (2, 2.20, 'center', gwp_label_dy),
    (3, 2.37, 'above', gwp_label_dy),#gwp_label_dy_b3_f4),
]
for sub, val, placement, dy in gwp_b_label_spec:
    if placement == 'below':
        y, va = val - dy, 'top'
    elif placement == 'above':
        y, va = val + dy, 'bottom'
    else:
        y, va = val, 'center'
    tb = ax.text(
        label_x_b, y, rf'$\mathbf{{b}}_{{{sub}}}$',
        transform=ax.get_yaxis_transform(),
        va=va, ha='left',
        color='#4a4a4c',
        fontsize=9,
        clip_on=False,
    )
    tb.set_path_effects([pe.withStroke(**stroke_kw)])

gwp_f_label_spec = [
    (1, 12.13, 'center', gwp_label_dy),
    (2, 10.31, 'center', gwp_label_dy),
    (3, 3.43, 'above', gwp_label_dy),
    (4, 3.27, 'center', gwp_label_dy_b3_f4),
]
for sub, val, placement, dy in gwp_f_label_spec:
    if placement == 'above':
        y, va = val + dy, 'bottom'
    elif placement == 'below':
        y, va = val - dy, 'top'
    else:
        y, va = val, 'center'
    tf = ax.text(
        label_x_f, y, rf'$\mathbf{{f}}_{{{sub}}}$',
        transform=ax.get_yaxis_transform(),
        va=va, ha='left',
        color='#2c2c2c',
        fontsize=9,
        clip_on=False,
    )
    tf.set_path_effects([pe.withStroke(**stroke_kw)])

fig.savefig(file_to_save + '_uncertainty_GWP100a.png', dpi=600, bbox_inches='tight')
# ax = axs[0] if isinstance(axs, (list, tuple, np.ndarray)) else axs
# # --- label positions: use the reported-point y-values (the centers) ---
# label_x = 1.01  # axes-coordinate; move to 0.98/1.02 if needed
# # b labels: bottom-to-top numbering (b1 lowest)
# for i, val in enumerate(sorted(biobased_GWPs), start=1):
#     ax.text(
#         label_x, val, rf'$b_{i}$',
#         transform=ax.get_yaxis_transform(),
#         va='center', ha='left',
#         color='#c0c1c2',
#         fontsize=6,
#         fontweight='bold',
#         clip_on=False,
#     )
# # f labels: top-to-bottom numbering (f1 highest) to match your example figure
# for i, val in enumerate(sorted(fossilbased_GWPs, reverse=True), start=1):
#     ax.text(
#         label_x, val, rf'$f_{i}$',
#         transform=ax.get_yaxis_transform(),
#         va='center', ha='left',
#         color='#646464',
#         fontsize=6,
#         fontweight='bold',
#         clip_on=False,
#     )
# fig.savefig(file_to_save + '_uncertainty_GWP100a.png', dpi=600, bbox_inches='tight')

#%% FEC

biobased_FECs = [-0.21,26, 27.7, 32.7]
fossilbased_FECs = [59.2, 60.8, 112, 124]

FEC_uncertainty = [results_dict['Uncertainty']['FEC'][modes[0]],
                    #results_dict['Uncertainty']['FEC'][modes[1]],
                    #results_dict['Uncertainty']['FEC'][modes[2]],
                    #results_dict['Uncertainty']['FEC'][modes[3]]
                    ]


biobased_lit_FEC_values = [0,1, 2, 3] #!!!
fig, axs= contourplots.box_and_whiskers_plot(uncertainty_data=FEC_uncertainty, 
                          baseline_values=[results_dict['Baseline']['FEC'][mode] for mode in modes], 
                          #baseline_marker_shapes=["p", "s", "D"],
                          baseline_marker_shapes=["p"],
                          baseline_marker_sizes=[10],
                          #baseline_marker_sizes=[10, 6, 6,],
                          baseline_locations=[1],
                          #baseline_locations=[1,2,3],
                          baseline_marker_colors=['w'],
                          # baseline_marker_colors=['w','w','w'],
                          boxcolor='#A100A1',
                          ranges_for_comparison=[get_small_range(i, 0.061) for i in biobased_FECs+fossilbased_FECs],
                          ranges_for_comparison_colors=['#c0c1c2' for i in range(len(biobased_FECs))] +\
                                                       ['#646464' for i in range(len(fossilbased_FECs))],
                          values_for_comparison=biobased_lit_FEC_values,
                          n_minor_ticks=1,
                          show_x_ticks=True,
                          x_tick_labels=scenario_name_labels,
                          x_tick_wrap_width=6,
                          y_label=r"$\mathbf{FEC}$",
                          y_units=FEC_units,
                          y_ticks=np.arange(-30, 140., 10.),
                          save_file=False,
                          fig_height=5.5,
                          fig_width = 3.,
                          box_width=0.65,
                          filename=file_to_save+'_uncertainty_FEC',
                          dpi=600,)

ax = axs[0] if isinstance(axs, (list, tuple, np.ndarray)) else axs
label_x = 1.01
fec_label_dy = 2.0
stroke_kw = dict(linewidth=2.8, foreground='w')

# b: b₀=-0.21; b₁=26; b₂=27.7; b₃=32.7 — subscripts tied to these y-values only
fec_b_label_spec = [
    (0, -0.21, 'center'),
    (1, 26.0, 'below'),
    (2, 27.7, 'above'),
    (3, 32.7, 'above'),
]
for sub, val, placement in fec_b_label_spec:
    if placement == 'below':
        y, va = val - fec_label_dy, 'top'
    elif placement == 'above':
        y, va = val + fec_label_dy, 'bottom'
    else:
        y, va = val, 'center'
    tb = ax.text(
        label_x, y, rf'$\mathbf{{b}}_{{{sub}}}$',
        transform=ax.get_yaxis_transform(),
        va=va, ha='left',
        color='#4a4a4c',
        fontsize=9,
        clip_on=False,
    )
    tb.set_path_effects([pe.withStroke(**stroke_kw)])

# f: f₁=124; f₂=112; f₃=60.8; f₄=59.2 — explicit (no sort)
fec_f_label_spec = [
    (1, 124.0, 'center'),
    (2, 112.0, 'center'),
    (3, 60.8, 'above'),
    (4, 59.2, 'below'),
]
for sub, val, placement in fec_f_label_spec:
    if placement == 'above':
        y, va = val + fec_label_dy, 'bottom'
    elif placement == 'below':
        y, va = val - fec_label_dy, 'top'
    else:
        y, va = val, 'center'
    tf = ax.text(
        label_x, y, rf'$\mathbf{{f}}_{{{sub}}}$',
        transform=ax.get_yaxis_transform(),
        va=va, ha='left',
        color='#2c2c2c',
        fontsize=9,
        clip_on=False,
    )
    tf.set_path_effects([pe.withStroke(**stroke_kw)])

fig.savefig(file_to_save + '_uncertainty_FEC.png', dpi=600, bbox_inches='tight')
# ax = axs[0] if isinstance(axs, (list, tuple, np.ndarray)) else axs
# label_x = 1.01  # axes-coordinate: move left/right if you need
# # b labels (bottom-to-top): b1 at smallest biobased_FEC
# for i, val in enumerate(sorted(biobased_FECs), start=1):
#     ax.text(
#         label_x, val, rf'$b_{i}$',
#         transform=ax.get_yaxis_transform(),
#         va='center', ha='left',
#         color='#c0c1c2',
#         fontsize=6, fontweight='bold',
#         clip_on=False,
#     )
# # f labels (top-to-bottom): f1 at largest fossilbased_FEC (to match the example figure)
# for i, val in enumerate(sorted(fossilbased_FECs, reverse=True), start=1):
#     ax.text(
#         label_x, val, rf'$f_{i}$',
#         transform=ax.get_yaxis_transform(),
#         va='center', ha='left',
#         color='#646464',
#         fontsize=6, fontweight='bold',
#         clip_on=False,
#     )
# fig.savefig(file_to_save + '_uncertainty_FEC.png', dpi=600, bbox_inches='tight')
#%% TEA breakdown figure
import matplotlib.pyplot as plt


# df_TEA_breakdown['Net electricity production']*=-1
# df_TEA_breakdown = df_TEA_breakdown.rename(columns={'Net electricity production': 'Net electricity demand'})

# df_TEA_breakdown = df_TEA_breakdown.rename(columns={'Material cost': 'Operating cost'})
df_TEA_breakdown = bst.UnitGroup.df_from_groups(
    unit_groups,
    fraction=True,
    scale_fractions_to_positive_values=True,
)
df_TEA_breakdown = df_TEA_breakdown.rename(columns={'Material cost': 'Operating cost'})
# Tabular export (single-line column names for Excel)
try:
    df_TEA_breakdown.to_excel(
        file_to_save + 'TEA_breakdown_table.xlsx',
        engine='openpyxl',
    )
    print('Saved TEA breakdown table:', file_to_save + 'TEA_breakdown_table.xlsx')
except Exception as exc:
    print('TEA breakdown Excel export skipped:', exc)
# Display names for plot x-axis (multi-line)
# TEA_COLORS = [
#     '#7BBD84', '#F7C652', '#63C6CE', '#94948C', '#734A8C', '#D1C0E1',
#     '#648496', '#B97A57', '#D1C0E1', '#F8858A', '#F8858A',
# ]
TEA_COLORS = [
    '#7BBD84',  # feedstock_handling
    '#F7C652',  # conversion
    '#63C6CE',  # separation
    '#94948C',  # wastewater system
    '#734A8C',  # storage
    '#D1C0E1',  # boiler & turbogenerator
    '#648496',  # cooling utility facilities
    '#B97A57',  # other facilities
    '#9C7FB8',  # heat exchanger network
    '#F8858A',  # natural gas (for steam generation)
    '#C94C68',  # natural gas (for product drying)
    '#5B8FA8',  # fixed operating costs
]
df_tea_plot = df_TEA_breakdown.rename(
    columns={
        'Installed equipment cost': 'Installed\nequipment\ncost',
        'Cooling duty': 'Cooling\nduty',
        'Heating duty': 'Heating\nduty',
        'Electricity consumption': 'Electricity\nconsumption',
        'Operating cost': ' Operating\ncost',
    }
)
df_plot = df_tea_plot.T
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 10,'axes.labelsize': 11,'axes.labelweight':'bold','xtick.labelsize': 6,
'ytick.labelsize': 9,})
fig, ax = plt.subplots(figsize=(20, 10))
df_plot.plot(
    kind='bar',
    stacked=True,
    ax=ax,
    width=0.65,
    edgecolor='none',
    color=TEA_COLORS[: df_plot.shape[1]],
)
plt.setp(ax.get_xticklabels(), fontweight='bold')
ax.axhline(0.0, color='k', linewidth=0.9, zorder=5)
ax.set_ylabel('Cost and Utility Breakdown [%]',fontweight='bold')
ax.yaxis.label.set_fontsize(8)
ax.set_xlabel('')
ax.set_xticklabels(ax.get_xticklabels(), rotation=0, ha='center')
ax.tick_params(axis='x', labelsize=7)
ax.tick_params(axis='y',labelsize=7)
ax.set_ylim(-25, 105)
leg=ax.legend(
    title='Process area',
    bbox_to_anchor=(1.02, 1.0),
    loc='upper left',
    fontsize=5,
    title_fontsize=6,
    frameon=True,
    borderpad=0.3,
    labelspacing=0.35,
    handlelength=1.2,
    handletextpad=0.5,
)
leg.set_title('Process area', prop={'size': 6, 'weight': 'normal'})
for text in leg.get_texts():
    text.set_fontweight('normal')
fig.tight_layout(pad=1.2)

fig.subplots_adjust(bottom=0.22, right=0.72)
# plt.tight_layout()
tea_fig_path = file_to_save + 'TEA_breakdown_stacked_bar_plot.png'
plt.savefig(tea_fig_path, dpi=300, bbox_inches='tight')
print('Saved TEA breakdown figure:', tea_fig_path)
plt.close(fig)
#TODO foramt code for tea breakdown for better figure
# df_TEA_breakdown = bst.UnitGroup.df_from_groups(
#     unit_groups, fraction=True,
#     scale_fractions_to_positive_values=True,
# )

# df_TEA_breakdown = df_TEA_breakdown.rename(
#      columns={
#          "Installed equipment cost": "Installed\nequipment\ncost",
#          "Cooling duty": "Cooling\nduty",
#          "Heating duty": "Heating\nduty",
#          "Electricity consumption": "Electricity\n consumption",
#          "Material cost": " Operating\n cost",
#      }
#  )
# import matplotlib.pyplot as plt
# plt.rcParams.update({
#     'font.size': 5,          # base font
#     'axes.labelsize': 5,    # x/y axis label sizes
#     'xtick.labelsize': 5,   # x tick label size
#     'ytick.labelsize': 5,   # y tick label size
#     'legend.fontsize': 5,   # legend text size
# })
# contourplots.stacked_bar_plot(dataframe=df_TEA_breakdown, 
#                  # y_ticks=[-200, -175, -150, -125, -100, -75, -50, -25, 0, 25, 50, 75, 100, 125, 150, 175], 
#                  #y_ticks=[0, 20, 40, 60, 80, 100], 
#                  y_ticks=[-20, 0, 20, 40, 60, 80, 100], 
#                  y_label=r"$\mathbf{Cost}$" + " " + r"$\mathbf{and}$" + " " +  r"$\mathbf{Utility}$" + " " +  r"$\mathbf{Breakdown}$", 
#                  y_units = "%", 
#                  colors=['#7BBD84', '#F7C652', '#63C6CE', '#94948C', '#734A8C', '#D1C0E1', '#648496', '#B97A57', '#D1C0E1', '#F8858A', '#F8858A', ],
#                  # 'red', 'magenta'],
#                  filename=file_to_save+'TEA_breakdown_stacked_bar_plot',
#                  fig_height=5.5*1.1777*0.94*1.0975)

#%%

#%% LCA breakdown figures
# GWP
temp_GWP_breakdown_dict = results_dict['Baseline']['GWP Breakdown'][modes[0]]
GWP_breakdown_dict = {
                        # 'areas': list(temp_GWP_breakdown_dict.keys()), 
                      'contributions': [100*i for i in list(temp_GWP_breakdown_dict.values())]}
GWP_breakdown_list = [100*v for k, v in temp_GWP_breakdown_dict.items()]
df_GWP_breakdown = pd.DataFrame(GWP_breakdown_list,
                                            index=list(temp_GWP_breakdown_dict.keys()),
                                          # orient='index',
                                           # columns=['contributions'],
                                          )
# df_GWP_breakdown['contributions']=df_GWP_breakdown['contributions'].astype(float)


# df_GWP_breakdown['Net electricity production']*=-1
# df_GWP_breakdown = df_GWP_breakdown.rename(columns={'Net electricity production': 'Net electricity demand'})

contourplots.stacked_bar_plot(dataframe=df_GWP_breakdown, 
                              y_ticks=[0, 20, 40, 60, 80, 100], 
                  #TODO y_ticks=[-40, -20, 0, 20, 40, 60, 80, 100], 
                  # y_ticks=[-400, -300, -200, -100, 0, 100, 200, 300, 400], 
                 # y_ticks = []
                 # y_label=r"$\bfGWP-100a $" +" "+ r"$\bfBreakdown$",  
                 y_label =r"$\mathbf{GWP}_{\mathbf{100}}$" +" "+ r"$\mathbf{Breakdown}$",
                 y_units = "%", 
                  colors=['#E1F8C0', '#8FAE3E', '#607429', 
                          ],
                  hatch_patterns=('\\', '//', 'x',  '|',),
                  # '#94948C', '#734A8C', '#D1C0E1', '#648496', '#B97A57', '#F8858A', 'red', 'magenta'],
                 filename=file_to_save+'GWP_breakdown_stacked_bar_plot',
                 fig_width=2,
                 fig_height=5.5*1.1777*0.94)

# FEC
temp_FEC_breakdown_dict = results_dict['Baseline']['FEC Breakdown'][modes[0 ]]
FEC_breakdown_dict = {
                        # 'areas': list(temp_FEC_breakdown_dict.keys()), 
                      'contributions': [100*i for i in list(temp_FEC_breakdown_dict.values())]}
FEC_breakdown_list = [100*v for k, v in temp_FEC_breakdown_dict.items()]
df_FEC_breakdown = pd.DataFrame(FEC_breakdown_list,
                                            index=list(temp_FEC_breakdown_dict.keys()),
                                          # orient='index',
                                           # columns=['contributions'],
                                          )

# df_FEC_breakdown['Net electricity production']*=-1
# df_FEC_breakdown = df_FEC_breakdown.rename(columns={'Net electricity production': 'Net electricity demand'})

contourplots.stacked_bar_plot(dataframe=df_FEC_breakdown, 
                 # y_ticks=[-200, -175, -150, -125, -100, -75, -50, -25, 0, 25, 50, 75, 100, 125, 150, 175], 
                 #TODO y_ticks=[-100, -75, -50, -25, 0, 25, 50, 75, 100], 
                 y_ticks=[0, 25, 50, 75, 100],
                 y_label=r"$\mathbf{FEC}$" +" "+ r"$\mathbf{Breakdown}$", 
                 y_units = "%" , 
                 # colors=['#7BBD84', '#F7C652', '#63C6CE', '#94948C', '#734A8C', '#D1C0E1', '#648496', '#B97A57', '#F8858A', 'magenta'],
                 colors=['#FEC1FE', '#FF80FF', '#A100A1', 
                         ],
                 hatch_patterns=('\\', '//', 'x',  '|',),
                 filename=file_to_save+'FEC_breakdown_stacked_bar_plot',
                 fig_width=2,
                 fig_height=5.5*1.1777*0.94)

#%% Spearman's rank order correlation coefficients
from matplotlib import pyplot as plt
chdir(succinic_results_filepath)
plt.rcParams['font.sans-serif'] = "Arial"
plt.rcParams['font.size'] = "7.5"

bst_plots = bst.plots

rho = r"$\mathbf{\rho}$"

# mode = modes[0]
# fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['MPSP'][modes[0]],
#                            index=[i.element_name + ': ' + i.name for i in model.parameters],
#                            name='MPSP - Lab scale [batch] '+"["+MPSP_units+"]", color="#A97802",
#                            xlabel_fn=lambda i: "Spearman's "+rho+ " with "+i)
# fig[0].savefig(mode+'MPSP-Spearman.png', dpi=600, bbox_inches='tight',
#             facecolor=fig[0].get_facecolor(),
#             transparent=False)

# fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['GWP100a'][modes[1]],
#                            index=[i.element_name + ': ' + i.name for i in model.parameters],
#                            name='GWP100 - Lab scale [batch] '+"["+GWP_units+"]", color='#607429',
#                            xlabel_fn=lambda i: "Spearman's "+rho+ " with "+i)
# fig[0].savefig(mode+'GWP-Spearman.png', dpi=600, bbox_inches='tight',
#             facecolor=fig[0].get_facecolor(),
#             transparent=False)
# fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['FEC'][modes[2]],
#                            index=[i.element_name + ': ' + i.name for i in model.parameters],
#                            name='FEC - Lab scale [batch] '+"["+FEC_units+"]", color='#A100A1',
#                            xlabel_fn=lambda i: "Spearman's "+rho+ " with "+i)
# fig[0].savefig(mode+'FEC-Spearman.png', dpi=600, bbox_inches='tight',
#             facecolor=fig[0].get_facecolor(),
#             transparent=False)

# mode = modes[1]
# fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['MPSP'][modes[0]],
#                            index=[i.element_name + ': ' + i.name for i in model.parameters],
#                            name='MPSP - Lab scale [fed-batch] '+"["+MPSP_units+"]", color="#A97802",
#                            xlabel_fn=lambda i: "Spearman's "+rho+ " with "+i)
# fig[0].savefig(mode+'MPSP-Spearman.png', dpi=600, bbox_inches='tight',
#             facecolor=fig[0].get_facecolor(),
#             transparent=False)

# fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['GWP100a'][modes[1]],
#                            index=[i.element_name + ': ' + i.name for i in model.parameters],
#                            name='GWP100 - Lab scale [fed-batch] '+"["+GWP_units+"]", color='#607429',
#                            xlabel_fn=lambda i: "Spearman's "+rho+ " with "+i)
# fig[0].savefig(mode+'GWP-Spearman.png', dpi=600, bbox_inches='tight',
#             facecolor=fig[0].get_facecolor(),
#             transparent=False)

# fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['FEC'][modes[2]],
#                            index=[i.element_name + ': ' + i.name for i in model.parameters],
#                            name='FEC - Lab scale [fed-batch] '+"["+FEC_units+"]", color='#A100A1',
#                            xlabel_fn=lambda i: "Spearman's "+rho+ " with "+i)
# fig[0].savefig(mode+'FEC-Spearman.png', dpi=600, bbox_inches='tight',
#             facecolor=fig[0].get_facecolor(),
#             transparent=False)

mode = modes[0]
import textwrap



index = [textwrap.fill(i.element_name + ': ' + i.name, width=15) for i in model.parameters]
fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['MPSP'][mode],
                           index=index,
                           name='MPSP - Pilot scale [fedbatch] '+"["+MPSP_units+"]", color="#A97802",
                           xlabel= "Spearman's "+rho+ " with "+ "MPSP")

fig[0].set_size_inches(10, len(index) * 0.35)
ax = fig[0].axes[0]
ax.tick_params(axis='y', pad=2, labelsize=5)
plt.subplots_adjust(left=0.4)

# fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['MPSP'][modes[0]],
#                            index=[i.element_name + ': ' + i.name for i in model.parameters],
#                            name='MPSP - Pilot scale [fedbatch] '+"["+MPSP_units+"]", color="#A97802",
#                            xlabel= "Spearman's "+rho+ " with "+ "MPSP")
# # Access the axes from the figure
# ax = fig[0].axes[0]  # assuming one subplot

# # Increase space between y-axis labels
# ax.tick_params(axis='y', pad=10)  # adds space between ticks and labels

# Save the figure

fig[0].savefig(mode+'MPSP-Spearman.png', dpi=600, bbox_inches='tight',
            facecolor=fig[0].get_facecolor(),
            transparent=False)

index = [textwrap.fill(i.element_name + ': ' + i.name, width=15) for i in model.parameters]
# Generate the Spearman plot for GWP100
fig = bst_plots.plot_spearman_1d(
    results_dict['Sensitivity']['Spearman']['GWP100a'][modes[0]],
    index=index,
    name='GWP100 - Pilot scale [fedbatch] [' + GWP_units + ']',
    color='#607429',
    xlabel="Spearman's " + rho + " with GWP100"
)


fig[0].set_size_inches(10, len(index) * 0.35)
ax = fig[0].axes[0]
ax.tick_params(axis='y', pad=2, labelsize=5)
plt.subplots_adjust(left=0.4)


# fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['GWP100a'][modes[0]],
#                            index=[i.element_name + ': ' + i.name for i in model.parameters],
#                            name='GWP100 - Pilot scale [fedbatch] '+"["+GWP_units+"]", color='#607429',
#                            xlabel= "Spearman's "+rho+ " with "+ "GWP100")


fig[0].savefig(mode+'GWP-Spearman.png', dpi=600, bbox_inches='tight',
            facecolor=fig[0].get_facecolor(),
            transparent=False)
index = [textwrap.fill(i.element_name + ': ' + i.name, width=15) for i in model.parameters]
fig = bst_plots.plot_spearman_1d(results_dict['Sensitivity']['Spearman']['FEC'][modes[0]],
                           index=[i.element_name + ': ' + i.name for i in model.parameters],
                           name='FEC - Pilot scale [fedbatch] '+"["+FEC_units+"]", color='#A100A1',
                           xlabel= "Spearman's "+rho+ " with "+ "FEC")


fig[0].set_size_inches(10, len(index) * 0.35)
ax = fig[0].axes[0]
ax.tick_params(axis='y', pad=2, labelsize=5)
plt.subplots_adjust(left=0.4)

fig[0].savefig(mode+'FEC-Spearman.png', dpi=600, bbox_inches='tight',
            facecolor=fig[0].get_facecolor(),
            transparent=False)
#TODO changed modes[] accordingly 
#TODO changed xlabel_fn paprmater in plot_spearman_1D results to xlabel
#%% Dunn et al. 2015 data - extracted using WebPlotDigitizer

# GHG-100
# Bar0, 12.126849894291754
# Bar1, 1.8266384778012683
# Bar2, 3.247357293868922

# FEC
# Bar0, 112.33870967741936
# Bar1, 42.05645161290324
# Bar2, 27.66129032258065


#%% GHG-100

## GREET 2022
# succinic acid, succinic acid bioproduct from sugars (corn stover): 0.7036 kg-CO2-eq/kg-SA
# incl. EOL GWP (1.4937 kg-CO2-eq/kg-SA): 2.20 kg-CO2-eq/kg-SA

## Dunn et al. 2015 (all cradle-to-grave)
# fossil-derived: 12.13 kg-CO2-eq/kg-SA
# corn stover-based, EDI: 3.25 kg-CO2-eq/kg-SA
# corn stover-based, LLE: 1.83 kg-CO2-eq/kg-SA

## Cok et al. 2014
# corn-based w/ dir. crystallization: 0.88 kg-CO2-eq/kg-SA
# incl. EOL GWP (1.4937 kg-CO2-eq/kg-SA): 2.37 kg-CO2-eq/kg-SA

# fossil-based (3 alternative processes): 1.78, 1.94, 8.82 kg-CO2-eq/kg-SA
# incl. EOL GWP (1.4937 kg-CO2-eq/kg-SA): 3.27,  3.43, 10.31 kg-CO2-eq/kg-SA


#%% FEC
## GREET 2022
# succinic acid, succinic acid bioproduct from sugars (corn stover): 26 MJ-eq/kg-SA (of which all 26 MJ-eq/kg-SA from natural gas)

## Dunn et al. 2015 (all cradle-to-gate)
# fossil-derived: 112 MJ-eq/kg-SA
# corn stover-based, EDI: 42.1 MJ-eq/kg-SA
# corn stover-based, LLE: 27.7 MJ-eq/kg-SA

## Cok et al. 2014
# corn-based w/ dir. crystallization: 32.7 MJ-eq/kg-SA

# fossil-based (3 alternative processes): 60.8, 59.2, 124.3 MJ-eq/kg-SA



## ecoinvent 3.8
# succinic acid production, GLO: 67.463 MJ-eq/kg-SA
# market for succinic acid, GLO: 68.19 MJ-eq/kdg-SA

#%% IPCC 2013 GWP100a

## ecoinvent 3.8
# succinic acid production, GLO: 3.182 kgCO2-eq/kg-SA
# incl. EOL GWP (1.4937 kg-CO2-eq/kg-SA): 4.6757 kg-CO2-eq/kg-SA

# market for succinic acid, GLO: 3.2322 kgCO2-eq/kg-SA
# incl. EOL GWP (1.4937 kg-CO2-eq/kg-SA): 4.7259 kg-CO2-eq/kg-SA

