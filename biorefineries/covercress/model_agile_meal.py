#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov 11 16:21:14 2026

@author: princyk2
"""

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CoverCress + Soybean agile model for meal co-product (no protein isolate).

Run:
    %runfile .../covercress/system_agile_meal.py --wdir
    %runfile .../covercress/model_agile_meal.py --wdir
"""

import biosteam as bst
from biosteam.evaluation import Model, Metric
from types import SimpleNamespace

from biorefineries.covercress.system_agile_meal import (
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
    meal,
    s,
    saf_tea,
    soybean_feed,
    soybean_mode,
    soybean_sys,
    u,
    BT,
    GWP,
    _make_mode_LCA,
    net_power_kWh_yr,
    agile_FEC_yr,
    material_GWP_yr, material_FEC_yr,
    covercress_feedstock_GWP_yr, soybean_feedstock_GWP_yr,
    hydrogen_GWP_yr, hexane_GWP_yr, NaOH_GWP_yr, enzyme_GWP_yr, citric_GWP_yr, Pt_GWP_yr,
    covercress_feedstock_FEC_yr, soybean_feedstock_FEC_yr,
    hydrogen_FEC_yr, hexane_FEC_yr, NaOH_FEC_yr, enzyme_FEC_yr, citric_FEC_yr, Pt_FEC_yr,
    get_labor_cost, kJ_per_GGE,
)
from biorefineries.covercress.process_settings import CFs
import biorefineries.covercress.system_meal as _sys
import biorefineries.covercress.system_agile_meal as _agile_sys
from biorefineries.covercress.agile_residual_GWP_protein_CI import register_season_protein_CI

get_CC_protein_CI, get_soy_protein_CI = register_season_protein_CI(_agile_sys, meal)

product_stream = SAF

def get_MSP():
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
get_electricity_credit = lambda: net_power_kWh_yr() * bst.PowerUtility.price / 1e6
get_NPV = lambda: saf_tea.NPV

get_GWP = lambda: (
    float(agile_GWP_yr()) / agile.flow_rates[SAF]
    if agile.flow_rates.get(SAF, 0.0) else float('nan')
)

get_CI_hybrid = lambda: get_allocation_CIs()['hybrid']
get_CI_displacement = lambda: get_allocation_CIs()['displacement']
get_CI_mass = lambda: get_allocation_CIs()['mass']
get_CI_energy = lambda: get_allocation_CIs()['energy']
get_CI_economic = lambda: get_allocation_CIs()['economic']

def get_lca():
    return _make_mode_LCA(covercress_mode)

m_SAF_yr = lambda: agile.flow_rates[SAF]

metrics = [
    Metric('Minimum selling price', get_MSP_GGE, '$/GGE', 'Biorefinery'),
    Metric('Minimum selling price (per L)', get_MSP_L, '$/L', 'Biorefinery'),
    Metric('Product yield', get_yield, '10^6 kg/yr', 'Biorefinery'),
    Metric('Meal yield', lambda: agile.flow_rates.get(meal, 0.0) / 1e6, '10^6 kg/yr', 'Biorefinery'),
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
    Metric('CI Hybrid (primary)', get_CI_hybrid_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Full displacement', get_CI_displacement_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Mass allocation', get_CI_mass_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Energy allocation', get_CI_energy_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI Economic allocation', get_CI_economic_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('Total CI', get_GWP_gMJ, 'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Feedstock',
           lambda: _to_g_MJ((covercress_feedstock_GWP_yr() + soybean_feedstock_GWP_yr()) / m_SAF_yr()),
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
    # Residual GWP after fossil fuel displacement per kg meal, by season
    Metric('CC protein CI', get_CC_protein_CI, 'kg-CO2-eq/kg', 'Biorefinery'),
    Metric('Soy protein CI', get_soy_protein_CI, 'kg-CO2-eq/kg', 'Biorefinery'),
]

exclude_from_globals = [
    'search', 'register', 'register_safely', 'discard', 'clear',
    'mark_safe_to_replace', 'unmark_safe_to_replace',
]
namespace_dict = {}
namespace_dict.update({k: s.__getitem__(k) for k in s.__dir__() if k not in exclude_from_globals})
namespace_dict.update({k: u.__getitem__(k) for k in u.__dir__() if k not in exclude_from_globals})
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
namespace_dict['CFs'] = CFs
namespace_dict['GWP'] = GWP
namespace_dict['meal'] = meal
namespace_dict['naphtha_product'] = naphtha_product
namespace_dict['green_diesel'] = green_diesel
namespace_dict['propane'] = propane
namespace_dict['cc_comp'] = SimpleNamespace()
namespace_dict['soy_comp'] = SimpleNamespace()

num_sims = 3

def reset_and_reload():
    print('Emptying recycles ...')
    covercress_sys.empty_recycles()
    soybean_sys.empty_recycles()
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
        # Season lengths from UA Load (days → hours on each mode)
        total_hours = (
            covercress_mode.operating_hours + soybean_mode.operating_hours
        )
        saf_tea.operating_days = total_hours / 24.0
        saf_tea.labor_cost = get_labor_cost()
        # Keep mode flow_rate and stream F_mass aligned (Load may set either)
        if getattr(covercress_mode, 'flow_rate', None) is not None:
            covercress_feed.F_mass = float(covercress_mode.flow_rate)
        if getattr(soybean_mode, 'flow_rate', None) is not None:
            soybean_feed.F_mass = float(soybean_mode.flow_rate)
        covercress_sys.empty_recycles()
        soybean_sys.empty_recycles()
        for _ in range(num_sims):
            agile.simulate()
    except Exception as e:
        print('Error in model spec: %s' % str(e).lower())
        run_bugfix_barrage()

model = covercress_model = Model(
    covercress_sys,
    metrics,
    exception_hook='warn',
    retry_evaluation=False,
)
model.specification = model_specification