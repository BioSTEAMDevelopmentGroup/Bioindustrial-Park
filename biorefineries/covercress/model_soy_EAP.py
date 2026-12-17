#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Soybean-only EAP model (single plant).

Load system first, then this model:
    %runfile .../covercress/system_soy_EAP.py --wdir
    %runfile .../covercress/model_soy_EAP.py --wdir

Requires material helpers in system_soy_EAP
(hydrogen_GWP_yr, hexane_GWP_yr, ..., material_FEC_yr, agile_FEC_yr, net_power_kWh_yr, ...).
"""

# %%
# =============================================================================
# Setup
# =============================================================================

import biosteam as bst
from biosteam.evaluation import Model, Metric
from types import SimpleNamespace

from biorefineries.covercress.system_soy_EAP import (
    SAF,
    SAF_liquid_density,
    oil_extraction_sys,
    feed,
    feedstock,
    get_allocation_CIs,
    covercress_LCA,
    protein_isolate,
    green_diesel,
    naphtha_product,
    propane,
    s,
    u,
    saf_tea,
    BT,
    GWP,
    # material / feedstock helpers (add these in system_soy_EAP if missing)
    feedstock_GWP_yr,
    material_GWP_yr,
    hydrogen_GWP_yr,
    hexane_GWP_yr,
    NaOH_GWP_yr,
    enzyme_GWP_yr,
    citric_GWP_yr,
    Pt_GWP_yr,
    feedstock_FEC_yr,
    material_FEC_yr,
    hydrogen_FEC_yr,
    hexane_FEC_yr,
    NaOH_FEC_yr,
    enzyme_FEC_yr,
    citric_FEC_yr,
    Pt_FEC_yr,
    agile_FEC_yr,       # total FEC MJ/yr (name kept for metric compatibility)
    net_power_kWh_yr,
)
import biorefineries.covercress.system_soy_EAP as _sys
from biorefineries.covercress.process_settings import CFs

kJ_per_GGE = 114000.0
get_annual_hours = lambda: saf_tea.operating_days * 24
product_stream = SAF
num_sims = 3

# %%
# =============================================================================
# Overall biorefinery metrics
# =============================================================================

def get_MSP():
    # solve_price returns break-even; SAF.price stays at market for MFPP / economic CI
    return saf_tea.solve_price(product_stream)

get_MSP_L = lambda: get_MSP() * SAF_liquid_density

def _saf_LHV_kJ_per_kg():
    return float(SAF.LHV) / float(SAF.F_mass) if SAF.F_mass else float('nan')

def get_MSP_GGE():
    return get_MSP() * kJ_per_GGE / _saf_LHV_kJ_per_kg()

def _to_g_MJ(kg_per_kg):
    """kg CO2e/kg SAF → g CO2e/MJ SAF."""
    return kg_per_kg * 1000.0 / (_saf_LHV_kJ_per_kg() / 1000.0)

# Annual SAF mass [kg/yr]
m_SAF_yr = lambda: float(SAF.F_mass) * get_annual_hours()

get_yield = lambda: m_SAF_yr() / 1e6
get_protein_yield = lambda: float(protein_isolate.F_mass) * get_annual_hours() / 1e6
get_diesel_yield = lambda: float(green_diesel.F_mass) * get_annual_hours() / 1e6
get_naphtha_yield = lambda: float(naphtha_product.F_mass) * get_annual_hours() / 1e6
get_propane_yield = lambda: float(propane.F_mass) * get_annual_hours() / 1e6

get_MFPP_soy = lambda: saf_tea.solve_price(feedstock)

get_overall_TCI = lambda: saf_tea.TCI / 1e6
get_overall_installed_cost = lambda: saf_tea.installed_equipment_cost / 1e6
get_overall_AOC = lambda: saf_tea.AOC / 1e6
get_material_cost = lambda: saf_tea.material_cost / 1e6
get_annual_sale = lambda: saf_tea.sales / 1e6

# Net electricity revenue [MM$/yr]; net_power_kWh_yr = (prod - cons)*hours
get_electricity_credit = lambda: net_power_kWh_yr() * bst.PowerUtility.price / 1e6

get_NPV = lambda: saf_tea.NPV

# Unallocated LCA CI [kg CO2e/kg SAF]
get_GWP = lambda: float(covercress_LCA.GWP)

# Allocation CIs [kg CO2e/kg SAF]
get_CI_hybrid = lambda: get_allocation_CIs()['hybrid']
get_CI_displacement = lambda: get_allocation_CIs()['displacement']
get_CI_mass = lambda: get_allocation_CIs()['mass']
get_CI_energy = lambda: get_allocation_CIs()['energy']
get_CI_economic = lambda: get_allocation_CIs()['economic']

get_CI_hybrid_gMJ = lambda: _to_g_MJ(get_CI_hybrid())
get_CI_displacement_gMJ = lambda: _to_g_MJ(get_CI_displacement())
get_CI_mass_gMJ = lambda: _to_g_MJ(get_CI_mass())
get_CI_energy_gMJ = lambda: _to_g_MJ(get_CI_energy())
get_CI_economic_gMJ = lambda: _to_g_MJ(get_CI_economic())
get_GWP_gMJ = lambda: _to_g_MJ(get_GWP())

# Category CI: (kg CO2e/yr) / (kg SAF/yr) → kg/kg → g/MJ
def _ci_gMJ_from_yr(gwp_yr_fn):
    return _to_g_MJ(gwp_yr_fn() / m_SAF_yr())

metrics = [
    Metric('Minimum selling price', get_MSP_GGE, '$/GGE', 'Biorefinery'),
    Metric('Minimum selling price (per L)', get_MSP_L, '$/L', 'Biorefinery'),
    Metric('Product yield', get_yield, '10^6 kg/yr', 'Biorefinery'),
    Metric('Protein isolate yield', get_protein_yield, '10^6 kg/yr', 'Biorefinery'),
    Metric('Green diesel yield', get_diesel_yield, '10^6 kg/yr', 'Biorefinery'),
    Metric('Naphtha yield', get_naphtha_yield, '10^6 kg/yr', 'Biorefinery'),
    Metric('Propane yield', get_propane_yield, '10^6 kg/yr', 'Biorefinery'),
    Metric('Maximum Soybean purchase price', get_MFPP_soy, '$/kg', 'Biorefinery'),
    Metric('Total capital investment', get_overall_TCI, '10^6 $', 'Biorefinery'),
    Metric('Total installed equipment cost', get_overall_installed_cost, '10^6 $', 'Biorefinery'),
    Metric('Annual operating cost', get_overall_AOC, '10^6 $/yr', 'Biorefinery'),
    Metric('Annual material cost', get_material_cost, '10^6 $/yr', 'Biorefinery'),
    Metric('Annual product sale', get_annual_sale, '10^6 $/yr', 'Biorefinery'),
    Metric('Annual electricity credit', get_electricity_credit, '10^6 $/yr', 'Biorefinery'),
    Metric('Net present value', get_NPV, '$', 'TEA'),
    Metric('CI Hybrid', get_CI_hybrid_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Full displacement', get_CI_displacement_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Mass allocation', get_CI_mass_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Energy allocation', get_CI_energy_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Economic allocation', get_CI_economic_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('Total CI', get_GWP_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Feedstock',
           lambda: _ci_gMJ_from_yr(feedstock_GWP_yr), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials',
           lambda: _ci_gMJ_from_yr(material_GWP_yr), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - Hydrogen',
           lambda: _ci_gMJ_from_yr(hydrogen_GWP_yr), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - Hexane',
           lambda: _ci_gMJ_from_yr(hexane_GWP_yr), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - NaOH',
           lambda: _ci_gMJ_from_yr(NaOH_GWP_yr), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - NaCl',
           lambda: _ci_gMJ_from_yr(enzyme_GWP_yr), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - Citric_acid',
           lambda: _ci_gMJ_from_yr(citric_GWP_yr), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - Pt/Al2O3',
           lambda: _ci_gMJ_from_yr(Pt_GWP_yr), 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('Total FEC', lambda: agile_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Feedstock', lambda: feedstock_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials', lambda: material_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - Hydrogen', lambda: hydrogen_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - Hexane', lambda: hexane_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - NaOH', lambda: NaOH_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - enzyme', lambda: enzyme_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - Citric_acid', lambda: citric_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials breakdown - Pt/Al2O3', lambda: Pt_FEC_yr() / m_SAF_yr(), 'MJ/kg', 'Biorefinery'),
]

# %% Namespace (for UA parameter Excel)
namespace_dict = {}
exclude_from_globals = [
    'search', 'register', 'register_safely', 'discard', 'clear',
    'mark_safe_to_replace', 'unmark_safe_to_replace',
]
namespace_dict.update(
    {k: s.__getitem__(k) for k in s.__dir__() if k not in exclude_from_globals}
)
namespace_dict.update(
    {k: u.__getitem__(k) for k in u.__dir__() if k not in exclude_from_globals}
)
namespace_dict['feed'] = feed
namespace_dict['feedstock'] = feedstock
namespace_dict['oil_extraction_sys'] = oil_extraction_sys
namespace_dict['product_stream'] = SAF
namespace_dict['SAF'] = SAF
namespace_dict['saf_tea'] = namespace_dict['tea'] = saf_tea
namespace_dict['PowerUtility'] = bst.PowerUtility
namespace_dict['BT'] = BT
namespace_dict['_sys'] = _sys
namespace_dict['CFs'] = CFs
namespace_dict['GWP'] = GWP
namespace_dict['protein_isolate'] = protein_isolate
namespace_dict['naphtha_product'] = naphtha_product
namespace_dict['green_diesel'] = green_diesel
namespace_dict['propane'] = propane
namespace_dict['covercress_LCA'] = covercress_LCA
namespace_dict['soy_comp'] = SimpleNamespace()  # optional composition UA weights

# %% Model + bugfix
model = covercress_model = Model(
    oil_extraction_sys,
    metrics,
    exception_hook='warn',
    retry_evaluation=False,
)

def reset_and_reload():
    print('Emptying recycles ...')
    oil_extraction_sys.empty_recycles()
    print('Simulating soy EAP plant ...')
    for _ in range(num_sims):
        oil_extraction_sys.simulate()

def reset_and_switch_solver(solver_ID):
    oil_extraction_sys.empty_recycles()
    original_method = bst.System.converge_method
    bst.System.converge_method = solver_ID
    print(f'Trying {solver_ID} ...')
    try:
        for _ in range(num_sims):
            oil_extraction_sys.simulate()
    finally:
        bst.System.converge_method = original_method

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

def model_specification():
    try:
        oil_extraction_sys.empty_recycles()
        for _ in range(num_sims):
            oil_extraction_sys.simulate()
    except Exception as e:
        print('Error in model spec: %s' % str(e).lower())
        run_bugfix_barrage()

model.specification = model_specification