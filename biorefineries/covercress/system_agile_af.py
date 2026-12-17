#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CoverCress + Soybean agile year — animal-feed (meal) plant.

Same as system_agile.py, but plant from system_EAP_animalfeed
(co-product is meal, not protein_isolate).

Modes
-----
CoverCress : 100 d × 24 h = 2400 h
Soybean    : 200 d × 24 h = 4800 h
"""

import biosteam as bst
import thermosteam as tmo
from warnings import filterwarnings
import numpy as np

filterwarnings('ignore')

from biorefineries.covercress import system_EAP_animalfeed as cc
from biorefineries.covercress.process_settings import price, CFs
from biorefineries.tea.cellulosic_ethanol_tea import create_cellulosic_ethanol_tea
from biorefineries.covercress.lca import CovercressLCA
from biorefineries.covercress import tea as cc_tea

bst.preferences.update(flow='kg/hr', composition=True)

# ---------------------------------------------------------------------------
# Shared plant from system_EAP_animalfeed
# ---------------------------------------------------------------------------
covercress_sys = cc.oil_extraction_sys
u = covercress_sys.flowsheet.unit
s = covercress_sys.flowsheet.stream

debris_frac = cc.debris_frac
F_GATE_cc = 7760
F_GATE_soy = 7760

covercress_feed = u.C101.ins[0]
covercress_feed.price = price['Feedstock']

SAF = s.SAF
meal = s.meal
naphtha_product = s.naphtha_product
green_diesel = s.green_diesel
propane = s.propane

BT = cc.BT
CT = cc.CT
CWP = cc.CWP

# ---------------------------------------------------------------------------
# Soybean feed + system sharing the same units
# ---------------------------------------------------------------------------
u.C101.ins[0] = None

soybean_feed = bst.Stream(
    'soybean_feed',
    soybean=F_GATE_soy * (1 - debris_frac),
    Debris=F_GATE_soy * debris_frac,
    units='kg/hr',
    T=300.0,
    P=101325.0,
    price=price['Soybean'],
)
u.C101.ins[0] = soybean_feed

soybean_sys = bst.System.from_units('soybean_sys', covercress_sys.units)

# ---------------------------------------------------------------------------
# AgileSystem
# ---------------------------------------------------------------------------
agile = bst.AgileSystem()

@agile.operation_parameter(mode_dependent=True)
def set_feedstock_flow_rate(flow_rate, mode):
    mode.feedstock.F_mass = flow_rate

covercress_mode = agile.operation_mode(
    system=covercress_sys,
    operating_hours=100 * 24,
    feedstock=covercress_feed,
    flow_rate=F_GATE_cc,
)

soybean_mode = agile.operation_mode(
    system=soybean_sys,
    operating_hours=200 * 24,
    feedstock=soybean_feed,
    flow_rate=F_GATE_soy,
)

def simulate_agile():
    """Simulate agile year; on failure empty recycles and retry."""
    covercress_sys.empty_recycles()
    soybean_sys.empty_recycles()
    try:
        agile.simulate()
    except Exception as e:
        print(f'Agile simulate failed ({type(e).__name__}: {e})')
        print('Emptying recycles and retrying...')
        covercress_sys.empty_recycles()
        soybean_sys.empty_recycles()
        agile.simulate()

print('Simulating agile year (animal feed: CoverCress 100 d + Soybean 200 d)...')
simulate_agile()
print(f'Agile operating hours: {agile.operating_hours:.0f} h/yr')

# ---------------------------------------------------------------------------
# TEA
# ---------------------------------------------------------------------------
num_sims = 3
num_solve_tea = 3
SAF_liquid_density = 0.78

F_GATE = (F_GATE_cc * 100 + F_GATE_soy * 200) / 300
get_flow_dry_tpd = lambda: F_GATE * 24 / 907.185

OSBL_units = bst.get_OSBL(covercress_sys.cost_units)

saf_tea = create_cellulosic_ethanol_tea(agile, OSBL_units=OSBL_units)
saf_tea.IRR = 0.10
saf_tea.income_tax = 0.21
saf_tea.duration = (2016, 2046)
saf_tea.operating_days = 300
saf_tea.labor_cost = 3_212_962 * get_flow_dry_tpd() / 2205
if BT is not None:
    saf_tea.boiler_turbogenerator = BT


def set_market_prices():
    covercress_feed.price = price['Feedstock']
    soybean_feed.price = price['Soybean']
    SAF.price = price['SAF']
    meal.price = price['meal']
    naphtha_product.price = price['Naptha']
    green_diesel.price = price['Green_diesel']
    propane.price = price['Propane']
    if BT is not None:
        BT.natural_gas_price = price['Natural gas']
        if len(BT.ins) > 4:
            BT.ins[4].price = price['Lime']


def saf_price_per_L(price_per_kg, rho_kg_per_L=SAF_liquid_density):
    return price_per_kg * rho_kg_per_L


def solve_scenario(stream_to_solve, label=''):
    for _ in range(num_sims):
        simulate_agile()
    for _ in range(num_solve_tea):
        stream_to_solve.price = saf_tea.solve_price(stream_to_solve)
    print(f'\n{label}')
    print(f'  Stream     : {stream_to_solve.ID}')
    print(f'  Break-even : ${stream_to_solve.price:.4f}/kg')
    print(f'  NPV        : ${saf_tea.NPV:,.0f}')
    return stream_to_solve.price


def get_SAF_MPSP():
    mpsp_kg = solve_scenario(SAF, label='Scenario A: SAF MPSP (agile year, animal feed)')
    mpsp_L = saf_price_per_L(mpsp_kg)
    print(f'  Break-even : ${mpsp_L:.4f}/L  (${mpsp_kg:.4f}/kg)')
    return mpsp_kg, mpsp_L


def get_feed_MFPP(feed_stream, ref_price, label):
    saved_saf = SAF.price
    for _ in range(num_sims):
        simulate_agile()
    for _ in range(num_solve_tea):
        feed_stream.price = saf_tea.solve_price(feed_stream)
    mfpp = feed_stream.price
    print(f'\n{label}')
    print(f'  Stream              : {feed_stream.ID}')
    print(f'  Max feedstock price : ${mfpp:.4f}/kg')
    print(f'  Reference price     : ${ref_price:.4f}/kg')
    print(f'  NPV @ MFPP solve    : ${saf_tea.NPV:,.0f}')
    feed_stream.price = ref_price
    SAF.price = saved_saf
    return mfpp


def simulate_print(MSP_SAF_kg):
    MSP_SAF_L = saf_price_per_L(MSP_SAF_kg)
    market_SAF_L = saf_price_per_L(price['SAF'])
    print('\n========== TEA SUMMARY (AGILE YEAR, ANIMAL FEED) ==========')
    print(f'Operating days      : {saf_tea.operating_days:.0f}')
    print(f'Operating hours     : {saf_tea.operating_hours:.0f} h/yr')
    print(f'FCI                 : ${saf_tea.FCI/1e6:.2f} MM$')
    print(f'Material cost       : ${saf_tea.material_cost/1e6:.2f} MM$/yr')
    print(f'Utility cost        : ${saf_tea.utility_cost/1e6:.2f} MM$/yr')
    print(f'AOC                 : ${saf_tea.AOC/1e6:.2f} MM$/yr')
    print(f'\nSAF MPSP            : ${MSP_SAF_L:.4f}/L  (${MSP_SAF_kg:.4f}/kg)')
    print(f'Market SAF          : ${market_SAF_L:.4f}/L')
    print(f'Reference CoverCress: ${price["Feedstock"]:.4f}/kg')
    print(f'Reference Soybean   : ${price["Soybean"]:.4f}/kg')


def run_tea():
    set_market_prices()
    simulate_agile()
    print(f'FCI: ${saf_tea.FCI/1e6:.2f} MM$')

    MSP_SAF_kg, MSP_SAF_L = get_SAF_MPSP()
    mfpp_cc = get_feed_MFPP(
        covercress_feed, price['Feedstock'],
        'Scenario B1: CoverCress MFPP (soy at market)',
    )
    mfpp_soy = get_feed_MFPP(
        soybean_feed, price['Soybean'],
        'Scenario B2: Soybean MFPP (CoverCress at market)',
    )
    simulate_print(MSP_SAF_kg)

    print(f'\nTotal material: ${saf_tea.material_cost/1e6:.3f} MM$/yr')
    print('\n--- Annual feed mass (agile.flow_rates) ---')
    for feed_i, label in ((covercress_feed, 'CoverCress'), (soybean_feed, 'Soybean')):
        m_yr = agile.flow_rates.get(feed_i, 0.0)
        print(f'  {label:12s}  {m_yr/1e6:.3f} Mkg/yr  '
              f'@ ${feed_i.price:.4f}/kg')

    return MSP_SAF_L, mfpp_cc, mfpp_soy


MSP_SAF, MFPP_CC, MFPP_SOY = run_tea()

cc_tea.setup(covercress_sys, saf_tea, BT)
cc_tea.TEA_breakdown(print_output=True, fractions=False)
cc_tea.export_excel(path='covercress_agile_animalfeed_TEA_breakdown.xlsx', fraction=False)
cc_tea.plot_breakdown(path='covercress_agile_animalfeed_TEA_breakdown.png', fraction=True, show=False)

# ---------------------------------------------------------------------------
# LCA (agile year)
# ---------------------------------------------------------------------------
hours = agile.operating_hours
GWP = CFs['GWP_100']

m_cc_yr = agile.flow_rates.get(covercress_feed, 0.0)
m_soy_yr = agile.flow_rates.get(soybean_feed, 0.0)
m_saf_yr = agile.flow_rates.get(SAF, SAF.F_mass * hours)

covercress_feed.F_mass = m_cc_yr / hours if hours else 0.0
soybean_feed.F_mass = m_soy_yr / hours if hours else 0.0

SAF_product_IDs = [ID for ID in SAF.chemicals.IDs if SAF.imass[ID] > 1e-9]

agile_LCA = CovercressLCA(
    system=covercress_sys,
    CFs=CFs,
    feedstock=covercress_feed,
    feedstock_ID='Feedstock',
    input_biogenic_carbon_streams=[covercress_feed, soybean_feed],
    main_product=SAF,
    main_product_chemical_IDs=SAF_product_IDs,
    by_products=[meal, naphtha_product, green_diesel, propane],
    boiler=BT,
    cooling_tower=CT,
    chilled_water_processing_units=[CWP] if CWP else [],
    has_turbogenerator=(BT.power_utility.production > 0) if BT else False,
    add_EOL_GWP=True,
)
agile_LCA.complex_feeds['Soybean'] = (soybean_feed, 'wet')

feedstock_GWP_annual = 0.0
if m_saf_yr > 0:
    feedstock_GWP_annual = (
        m_cc_yr * GWP['Feedstock'] + m_soy_yr * GWP['Soybean']
    ) / m_saf_yr


def print_agile_lca():
    print('\n========== LCA SUMMARY (AGILE YEAR, ANIMAL FEED) ==========')
    print(f'SAF annual           : {m_saf_yr/1e6:.3f} Mkg/yr')
    print(f'CoverCress annual    : {m_cc_yr/1e6:.3f} Mkg/yr  '
          f'(CF={GWP["Feedstock"]:.3f} kg CO2e/kg)')
    print(f'Soybean annual       : {m_soy_yr/1e6:.3f} Mkg/yr  '
          f'(CF={GWP["Soybean"]:.3f} kg CO2e/kg)')
    print(f'\nFeedstock GWP (annual flows) : {feedstock_GWP_annual:.3f} kg CO2e/kg SAF')
    try:
        print(f'LCA feedstock_GWP (class)    : {agile_LCA.feedstock_GWP:.3f}')
        print(f'LCA material_GWP             : {agile_LCA.material_GWP:.3f}')
        print(f'LCA net_electricity_GWP      : {agile_LCA.net_electricity_GWP:.3f}')
        print(f'LCA direct_emissions_GWP     : {agile_LCA.direct_emissions_GWP:.3f}')
        print(f'LCA non-biogenic (+EOL)      : {agile_LCA.direct_non_biogenic_emissions_GWP:.3f}')
        print(f'LCA total GWP (class)        : {agile_LCA.GWP:.3f} kg CO2e/kg SAF')
        print('(Class total uses last-mode hourly utilities/emissions; '
              'feedstock line above is year-correct.)')
    except Exception as e:
        print(f'CovercressLCA detail print failed: {e}')


print_agile_lca()

print('\n========== DONE ==========')
print(f'SAF MPSP : ${MSP_SAF:.4f}/L')
print(f'MFPP CC  : ${MFPP_CC:.4f}/kg')
print(f'MFPP Soy : ${MFPP_SOY:.4f}/kg')
print(f'Feedstock GWP (annual): {feedstock_GWP_annual:.3f} kg CO2e/kg SAF')