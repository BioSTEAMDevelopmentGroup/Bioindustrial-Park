#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Soybean-only model for system_meal_soy (NOT agile).

Run:
    %runfile .../covercress/system_meal_soy.py --wdir
    %runfile .../covercress/model_meal_soy.py --wdir
"""

import biosteam as bst
from biosteam.evaluation import Model, Metric
from types import SimpleNamespace

from biorefineries.covercress.system_meal_soy import (
    SAF,
    SAF_liquid_density,
    oil_extraction_sys,
    feedstock,
    get_allocation_CIs,
    green_diesel,
    naphtha_product,
    propane,
    meal,
    s,
    u,
    saf_tea,
    BT,
    covercress_LCA,
    set_market_prices,
)
from biorefineries.covercress.process_settings import CFs, price
import biorefineries.covercress.system_meal_soy as _sys

# Same as agile modules
kJ_per_GGE = 114000.0
GWP = 'GWP 100yr'
op_hr = lambda: float(saf_tea.operating_hours)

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

# Annual mass [10^6 kg/yr]
def _annual_Mt(stream):
    return float(stream.F_mass) * op_hr() / 1e6

get_yield = lambda: _annual_Mt(SAF)
get_MFPP_soy = lambda: saf_tea.solve_price(feedstock)

get_overall_TCI = lambda: saf_tea.TCI / 1e6
get_overall_installed_cost = lambda: saf_tea.installed_equipment_cost / 1e6
get_overall_AOC = lambda: saf_tea.AOC / 1e6
get_material_cost = lambda: saf_tea.material_cost / 1e6
get_annual_sale = lambda: saf_tea.sales / 1e6

def get_electricity_credit():
    # net power [kW] * h/yr * $/kWh → MM$/yr
    return (oil_extraction_sys.power_utility.rate * op_hr()
            * bst.PowerUtility.price) / 1e6

get_NPV = lambda: saf_tea.NPV

# LCA total CI [kg CO2e/kg SAF]
get_GWP = lambda: float(covercress_LCA.GWP)
get_GWP_gMJ = lambda: _to_g_MJ(get_GWP())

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

def _feed_GWP_kg_per_kg_SAF(stream):
    if SAF.F_mass <= 0 or stream.F_mass <= 0:
        return 0.0
    cf = stream.characterization_factors.get(GWP, 0.0) or 0.0
    return float(stream.F_mass) * float(cf) / float(SAF.F_mass)

def _find_feed(*names):
    for st in oil_extraction_sys.feeds:
        if st.ID in names:
            return st
    return None

def get_lca():
    return covercress_LCA

metrics = [
    Metric('Minimum selling price', get_MSP_GGE, '$/GGE', 'Biorefinery'),
    Metric('Minimum selling price (per L)', get_MSP_L, '$/L', 'Biorefinery'),
    Metric('Product yield', get_yield, '10^6 kg/yr', 'Biorefinery'),
    Metric('Meal yield', lambda: _annual_Mt(meal), '10^6 kg/yr', 'Biorefinery'),
# namespace_dict['meal'] = meal
# drop protein_isolate / enzyme CI lines 'Biorefinery'),
    Metric('Green diesel yield', lambda: _annual_Mt(green_diesel), '10^6 kg/yr', 'Biorefinery'),
    Metric('Naphtha yield', lambda: _annual_Mt(naphtha_product), '10^6 kg/yr', 'Biorefinery'),
    Metric('Propane yield', lambda: _annual_Mt(propane), '10^6 kg/yr', 'Biorefinery'),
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
           lambda: _to_g_MJ(float(covercress_LCA.feedstock_GWP)),
           'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials',
           lambda: _to_g_MJ(float(covercress_LCA.material_GWP)),
           'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('Total FEC', lambda: float(covercress_LCA.FEC), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Feedstock', lambda: float(covercress_LCA.feedstock_FEC), 'MJ/kg', 'Biorefinery'),
    Metric('FEC - Materials', lambda: float(covercress_LCA.material_FEC), 'MJ/kg', 'Biorefinery'),
]

def _ci_feed_named(substr):
    for f in oil_extraction_sys.feeds:
        if substr.lower() in f.ID.lower():
            return _to_g_MJ(_feed_GWP_kg_per_kg_SAF(f))
    return 0.0

metrics += [
    Metric('CI - Materials breakdown - Hexane',
           lambda: _ci_feed_named('hexane') or _ci_feed_named('Hexane'),
           'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - Hydrogen',
           lambda: _ci_feed_named('hydrogen') or _ci_feed_named('h2'),
           'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - NaOH',
           lambda: _ci_feed_named('naoh'),
           'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - Citric_acid',
           lambda: _ci_feed_named('citric'),
           'g-CO2-eq/MJ', 'Biorefinery'),
    Metric('CI - Materials breakdown - Pt/Al2O3',
           lambda: _ci_feed_named('pt') or _ci_feed_named('catalyst'),
           'g-CO2-eq/MJ', 'Biorefinery'),
]

exclude_from_globals = [
    'search', 'register', 'register_safely', 'discard', 'clear',
    'mark_safe_to_replace', 'unmark_safe_to_replace',
]
namespace_dict = {}
namespace_dict.update({k: s.__getitem__(k) for k in s.__dir__() if k not in exclude_from_globals})
namespace_dict.update({k: u.__getitem__(k) for k in u.__dir__() if k not in exclude_from_globals})
namespace_dict['feedstock'] = feedstock
namespace_dict['flake_feed'] = feedstock
namespace_dict['soybean_feed'] = feedstock
namespace_dict['product_stream'] = SAF
namespace_dict['SAF'] = SAF
namespace_dict['saf_tea'] = namespace_dict['tea'] = saf_tea
namespace_dict['PowerUtility'] = bst.PowerUtility
namespace_dict['BT'] = BT
namespace_dict['_sys'] = _sys
namespace_dict['CFs'] = CFs
namespace_dict['GWP'] = GWP
namespace_dict['price'] = price
namespace_dict['meal'] = meal
namespace_dict['naphtha_product'] = naphtha_product
namespace_dict['green_diesel'] = green_diesel
namespace_dict['propane'] = propane
namespace_dict['covercress_LCA'] = covercress_LCA
namespace_dict['soy_comp'] = SimpleNamespace()

num_sims = 3

def reset_and_reload():
    print('Emptying recycles ...')
    oil_extraction_sys.empty_recycles()
    print('Simulating system ...')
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
        set_market_prices()
        saf_tea.labor_cost = 3212962 * (feedstock.F_mass * 24 / 907.185) / 2205
        oil_extraction_sys.empty_recycles()
        for _ in range(num_sims):
            oil_extraction_sys.simulate()
    except Exception as e:
        print('Error in model spec: %s' % str(e).lower())
        run_bugfix_barrage()

model = covercress_model = Model(
    oil_extraction_sys,
    metrics,
    exception_hook='warn',
    retry_evaluation=False,
)
model.specification = model_specification