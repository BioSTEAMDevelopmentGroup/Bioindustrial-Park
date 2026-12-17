#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Nov 10 11:39:47 2026

@author: princyk2
"""

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CoverCress + Soybean agile model for alkaline

Run after system_agile is loaded:
    %runfile .../covercress/system_agile.py --wdir
    %runfile .../covercress/model_agile.py --wdir
"""

# %%
# =============================================================================
# Setup
# =============================================================================

import biosteam as bst
from biosteam.evaluation import Model, Metric

from biorefineries.covercress.system_agile_alkaline import (
    SAF,
    SAF_liquid_density,
    agile,
    agile_GWP_yr,
    covercress_feed,
    covercress_mode,
    covercress_sys,
    get_allocation_CIs,
    green_diesel,
    naphtha_product,
    propane,
    protein_isolate,
    s,
    saf_tea,
    soybean_feed,
    soybean_mode,
    soybean_sys,
    u,
    BT,
    GWP,
    _make_mode_LCA,
    # annual (agile-year) category metrics
    net_power_kWh_yr,
    agile_FEC_yr,
    material_GWP_yr, material_FEC_yr,
    covercress_feedstock_GWP_yr, soybean_feedstock_GWP_yr,
    hydrogen_GWP_yr, hexane_GWP_yr, NaOH_GWP_yr, enzyme_GWP_yr, citric_GWP_yr, Pt_GWP_yr,
    covercress_feedstock_FEC_yr, soybean_feedstock_FEC_yr,
    hydrogen_FEC_yr, hexane_FEC_yr, NaOH_FEC_yr, enzyme_FEC_yr, citric_FEC_yr, Pt_FEC_yr,get_labor_cost,kJ_per_GGE
)
from biorefineries.covercress.process_settings import CFs
import biorefineries.covercress.system_alkaline as _sys #Agile module usually doesn’t own those process parameters for UA 
import biorefineries.covercress.system_agile_alkaline as _agile_sys
from biorefineries.covercress.agile_residual_GWP_protein_CI import register_season_protein_CI

get_CC_protein_CI, get_soy_protein_CI = register_season_protein_CI(_agile_sys, protein_isolate)

get_annual_hours = lambda: saf_tea.operating_days * 24

# %%
# =============================================================================
# Overall biorefinery metrics
# =============================================================================

product_stream = SAF

def get_MSP():
    # BioSTEAM pattern (cane, abm): solve_price only returns the price; SAF.price stays at market
    # so MFPP and economic allocation are evaluated at market product prices
    return saf_tea.solve_price(product_stream)

get_MSP_L = lambda: get_MSP() * SAF_liquid_density
def _saf_LHV_kJ_per_kg():
    return float(SAF.LHV) / float(SAF.F_mass) if SAF.F_mass else float('nan')
def get_MSP_GGE():
    return get_MSP() * kJ_per_GGE / _saf_LHV_kJ_per_kg()
def _to_g_MJ(kg_per_kg):
    return kg_per_kg * 1000.0 / (_saf_LHV_kJ_per_kg() / 1000.0)
get_CI_hybrid_gMJ = lambda: _to_g_MJ(get_CI_hybrid())
get_CI_displacement_gMJ = lambda: _to_g_MJ(get_CI_displacement())
get_CI_mass_gMJ = lambda: _to_g_MJ(get_CI_mass())
get_CI_energy_gMJ = lambda: _to_g_MJ(get_CI_energy())
get_CI_economic_gMJ = lambda: _to_g_MJ(get_CI_economic())
get_GWP_gMJ = lambda: _to_g_MJ(get_GWP())

get_yield = lambda: agile.flow_rates.get(SAF, 0.0) / 1e6

get_MFPP_cc = lambda: saf_tea.solve_price(covercress_feed)
get_MFPP_soy = lambda: saf_tea.solve_price(soybean_feed)

get_overall_TCI = lambda: saf_tea.TCI / 1e6
get_overall_installed_cost = lambda: saf_tea.installed_equipment_cost / 1e6
get_overall_AOC = lambda: saf_tea.AOC / 1e6
get_material_cost = lambda: saf_tea.material_cost / 1e6
get_annual_sale = lambda: saf_tea.sales / 1e6

# Net electricity over the agile year: each mode's net power (kW) x its hours, summed (net_power_kWh_yr, computed
# during agile.simulate()); price read when the metric is evaluated so UA samples of PowerUtility.price are used
get_electricity_credit = lambda: net_power_kWh_yr() * bst.PowerUtility.price / 1e6

get_NPV = lambda: saf_tea.NPV

# Year GWP from agile CovercressLCA bridge [kg CO2e/yr] → per kg SAF
get_GWP = lambda: (
    float(agile_GWP_yr()) / agile.flow_rates[SAF]
    if agile.flow_rates.get(SAF, 0.0)
    else float('nan')
)

# Allocation CIs [kg CO2e/kg SAF] — hybrid is primary method
get_CI_hybrid = lambda: get_allocation_CIs()['hybrid']
get_CI_displacement = lambda: get_allocation_CIs()['displacement']
get_CI_mass = lambda: get_allocation_CIs()['mass']
get_CI_energy = lambda: get_allocation_CIs()['energy']
get_CI_economic = lambda: get_allocation_CIs()['economic']


# Snapshot LCA builder (kept for imports; NOT used by the metrics: after agile.simulate() the flowsheet holds the
# last mode's state, so a single snapshot would mix CoverCress labels with soybean results)
#TODO include the yiled of naptha, protein,
def get_lca():
    return _make_mode_LCA(covercress_mode)

# Agile-year breakdowns: annual operation metrics (each mode x its hours, summed) / annual SAF
m_SAF_yr = lambda: agile.flow_rates[SAF]
metrics = [
    Metric('Minimum selling price', get_MSP_GGE, '$/GGE', 'Biorefinery'),
    # Metric('Minimum selling price', get_MSP, '$/kg', 'Biorefinery'),
    Metric('Minimum selling price (per L)', get_MSP_L, '$/L', 'Biorefinery'),
    Metric('Product yield', get_yield, '10^6 kg/yr', 'Biorefinery'),
    # Co-product annual yields over the agile year (both modes, each over its own operating hours)
    Metric('Protein isolate yield', lambda: agile.flow_rates.get(protein_isolate, 0.0) / 1e6, '10^6 kg/yr', 'Biorefinery'),
    Metric('Green diesel yield', lambda: agile.flow_rates.get(green_diesel, 0.0) / 1e6, '10^6 kg/yr', 'Biorefinery'),
    Metric('Naphtha yield', lambda: agile.flow_rates.get(naphtha_product, 0.0) / 1e6, '10^6 kg/yr', 'Biorefinery'),
    Metric('Propane yield', lambda: agile.flow_rates.get(propane, 0.0) / 1e6, '10^6 kg/yr', 'Biorefinery'),
    Metric('Maximum CoverCress purchase price', get_MFPP_cc, '$/kg', 'Biorefinery'),
    Metric('Maximum Soybean purchase price', get_MFPP_soy, '$/kg', 'Biorefinery'),
    Metric('Total capital investment', get_overall_TCI, '10^6 $', 'Biorefinery'),
    Metric('Total installed equipment cost', get_overall_installed_cost, '10^6 $', 'Biorefinery'),
    Metric('Annual operating cost', get_overall_AOC, '10^6 $/yr', 'Biorefinery'),
    Metric('Annual material cost', get_material_cost, '10^6 $/yr', 'Biorefinery'),
    Metric('Annual product sale', get_annual_sale, '10^6 $/yr', 'Biorefinery'),
    Metric('Annual electricity credit', get_electricity_credit, '10^6 $/yr', 'Biorefinery'),
    Metric('Net present value', get_NPV, '$', 'TEA'),
    # Metric('Total GWP100a', get_GWP, 'kg-CO2-eq/kg', 'Biorefinery'),
    # Primary + sensitivity allocation CIs (picked up in UA Excel LCA block)
    # Metric('CI Hybrid (primary)', get_CI_hybrid, 'kg-CO2-eq/kg', 'Biorefinery'),
    # Metric('CI Full displacement', get_CI_displacement, 'kg-CO2-eq/kg', 'Biorefinery'),
    # Metric('CI Mass allocation', get_CI_mass, 'kg-CO2-eq/kg', 'Biorefinery'),
    # Metric('CI Energy allocation', get_CI_energy, 'kg-CO2-eq/kg', 'Biorefinery'),
    # Metric('CI Economic allocation', get_CI_economic, 'kg-CO2-eq/kg', 'Biorefinery'),
    Metric('CI Hybrid (primary)', get_CI_hybrid_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Full displacement', get_CI_displacement_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Mass allocation', get_CI_mass_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Energy allocation', get_CI_energy_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Economic allocation', get_CI_economic_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('Total CI', get_GWP_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),

   
    Metric('CI - Feedstock',
       lambda: _to_g_MJ(
           (covercress_feedstock_GWP_yr() + soybean_feedstock_GWP_yr()) / m_SAF_yr()
       ),
       'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials', lambda: _to_g_MJ(material_GWP_yr() / m_SAF_yr()), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - Hydrogen', lambda: _to_g_MJ(hydrogen_GWP_yr() / m_SAF_yr()), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI- Materials breakdown - Hexane', lambda: _to_g_MJ(hexane_GWP_yr() / m_SAF_yr()), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - NaOH', lambda: _to_g_MJ(NaOH_GWP_yr() / m_SAF_yr()), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI- Materials breakdown - Enzyme', lambda: _to_g_MJ(enzyme_GWP_yr() / m_SAF_yr()), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - Citric_acid', lambda: _to_g_MJ(citric_GWP_yr() / m_SAF_yr()), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI- Materials breakdown - Pt/Al2O3', lambda: _to_g_MJ(Pt_GWP_yr() / m_SAF_yr()), 'g-CO2-eq/MJ', 'Biorefinery'),

    Metric('Total FEC', lambda: agile_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Feedstock', lambda: (covercress_feedstock_FEC_yr() + soybean_feedstock_FEC_yr()) / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials', lambda: material_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - Hydrogen', lambda: hydrogen_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - Hexane', lambda: hexane_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - NaOH', lambda: NaOH_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - Enzyme', lambda: enzyme_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - Citric_acid', lambda: citric_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - Pt/Al2O3', lambda: Pt_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    # Residual GWP after fossil fuel displacement per kg protein, by season
    Metric('CC protein CI', get_CC_protein_CI, 'kg-CO2-eq/kg', 'Biorefinery'),
    Metric('Soy protein CI', get_soy_protein_CI, 'kg-CO2-eq/kg', 'Biorefinery'),

]

# after Total GWP100a:

# %% Generate the required namespace
namespace_dict = {}
exclude_from_globals = [
    'search',
    'register',
    'register_safely',
    'discard',
    'clear',
    'mark_safe_to_replace',
    'unmark_safe_to_replace',
]

namespace_dict.update(
    {k: s.__getitem__(k) for k in s.__dir__() if k not in exclude_from_globals}
)
namespace_dict.update(
    {k: u.__getitem__(k) for k in u.__dir__() if k not in exclude_from_globals}
)
namespace_dict['covercress_feed'] = covercress_feed
namespace_dict['soybean_feed'] = soybean_feed
namespace_dict['covercress_mode'] = covercress_mode
namespace_dict['soybean_mode'] = soybean_mode
namespace_dict['product_stream'] = SAF
namespace_dict['SAF'] = SAF
namespace_dict['saf_tea'] = namespace_dict['tea'] = saf_tea
namespace_dict['agile'] = agile
namespace_dict['PowerUtility'] = bst.PowerUtility
namespace_dict['BT'] = BT
namespace_dict['_sys'] = _sys
# LCA CF uncertainty (±20% Triangular loads use these)
namespace_dict['CFs'] = CFs
namespace_dict['GWP'] = GWP
namespace_dict['protein_isolate'] = protein_isolate
namespace_dict['naphtha_product'] = naphtha_product
namespace_dict['green_diesel'] = green_diesel
namespace_dict['propane'] = propane
from types import SimpleNamespace # rebuilding the feed each when UA run on different compostion so simplename space will allow to store weights 
namespace_dict['cc_comp'] = SimpleNamespace()
namespace_dict['soy_comp'] = SimpleNamespace()
# %%
# model = covercress_model = Model(covercress_sys, metrics)

# # %% Bugfix barrage
# system = model._system

# def reset_and_reload():
#     print('Resetting cache and emptying recycles ...')
#     system.reset_cache()
#     system.empty_recycles()
   
#     print('Simulating agile year with baseline hexane ...')
#     agile.simulate()

# def reset_and_switch_solver(solver_ID):
#     system.reset_cache()
#     system.empty_recycles()
   
#     bst.System.converge_method = solver_ID
#     print(f'Trying {solver_ID} ...')
#     agile.simulate()

# def run_bugfix_barrage():
#     try:
#         reset_and_reload()
#     except Exception as e:
#         print(str(e))
#         try:
#             reset_and_switch_solver('fixedpoint')
#         except Exception as e:
#             print(str(e))
#             try:
#                 reset_and_switch_solver('aitken')
#             except Exception as e:
#                 print(str(e))
#                 print('Bugfix barrage failed.\n')
#                 raise e

# %% Model specification
num_sims=3
def model_specification():
    try:
        total_hours = (
            covercress_mode.operating_hours + soybean_mode.operating_hours
        )
        saf_tea.operating_days = total_hours / 24.0
        saf_tea.labor_cost = get_labor_cost()
        if getattr(covercress_mode, 'flow_rate', None) is not None:
            covercress_feed.F_mass = float(covercress_mode.flow_rate)
        if getattr(soybean_mode, 'flow_rate', None) is not None:
            soybean_feed.F_mass = float(soybean_mode.flow_rate)
        covercress_sys.empty_recycles()
        soybean_sys.empty_recycles()
        for _ in range(num_sims):
            agile.simulate()
        
    except Exception as e:
        str_e = str(e).lower()
        print('Error in model spec: %s' % str_e)
        run_bugfix_barrage()
# %% Model (cane agile: Model binds to AgileSystem)
model = covercress_model = Model(
    covercress_sys,              # Excel + empty_outlet_streams for 'warn'
    metrics,
    exception_hook='warn',
    retry_evaluation=False,
)

# No agile.reset_cache(): it makes the VLE columns (E102, D104, A104) rebuild their stages without the fixed column T,
# so they turn adiabatic and every later sample fails. Only recycles are emptied.
def reset_and_reload():
    print('Emptying recycles ...')
    covercress_sys.empty_recycles()
    soybean_sys.empty_recycles()
    # _sys.hexane_mass_ratio = 1.0
    print('Simulating agile year ...')
    for _ in range(num_sims):
        agile.simulate()

def reset_and_switch_solver(solver_ID):
    covercress_sys.empty_recycles()
    soybean_sys.empty_recycles()
    original_method = bst.System.converge_method
    bst.System.converge_method = solver_ID
    print(f'Trying {solver_ID} ...')
    try:
        for _ in range(num_sims):
           agile.simulate()
    finally:
        bst.System.converge_method = original_method   # later samples use the default solver again

def run_bugfix_barrage():
    try:
        reset_and_reload()
    except Exception as e:
        print(str(e))
        try:
            reset_and_switch_solver('fixedpoint')
        except Exception as e:
            print(str(e))
            try:
                reset_and_switch_solver('aitken')
            except Exception as e:
                print(str(e))
                print('Bugfix barrage failed.\n')
                raise e

#  def model_specification():
#     saf_tea.operating_days = (
#         covercress_mode.operating_hours + soybean_mode.operating_hours
#     ) / 24.0
#     agile.simulate()   # no try/except, no empty_recycles
model.specification = model_specification