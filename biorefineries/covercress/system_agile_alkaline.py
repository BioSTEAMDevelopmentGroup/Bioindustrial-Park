#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov  5 14:37:35 2026

@author: princyk2
"""

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CoverCress + Soybean agile year.

this agile ssytem is based on teh alkaline extraction of protein
"""

import biosteam as bst
from warnings import filterwarnings

filterwarnings('ignore')

from biorefineries.covercress import system_alkaline as cc
from biorefineries.covercress.process_settings import price, CFs
from biorefineries.covercress.lca import CovercressLCA
from biorefineries.tea.cellulosic_ethanol_tea import create_cellulosic_ethanol_tea
from biorefineries.covercress import tea_alkaline as cc_tea

bst.preferences.update(flow='kg/hr', composition=True)

# ---------------------------------------------------------------------------
# Plant system
# ---------------------------------------------------------------------------
covercress_sys = cc.oil_extraction_sys
u = covercress_sys.flowsheet.unit
s = covercress_sys.flowsheet.stream

debris_frac = cc.debris_frac
F_GATE_cc = 2458
F_GATE_soy = 2458

# Allocation properties for BioSTEAM tutorial API on AgileSystem
agile = bst.AgileSystem(
    stream_property_names=[
        'LHV',
        'energy-allocation',
        'revenue-allocation',
        'mass-allocation',
    ]
)




SAF = s.SAF
protein_isolate = s.protein_isolate
naphtha_product = s.naphtha_product
green_diesel = s.green_diesel
propane = s.propane
BT, CT, CWP = cc.BT, cc.CT, cc.CWP

covercress_feed = bst.Stream(
    'covercress_feed',
    covercress=F_GATE_cc * (1 - debris_frac),
    Debris=F_GATE_cc * debris_frac,
    units='kg/hr', T=300.0, P=101325.0,
    price=price['Feedstock'],
)
soybean_feed = bst.Stream(
    'soybean_feed',
    soybean=F_GATE_soy * (1 - debris_frac),
    Debris=F_GATE_soy * debris_frac,
    units='kg/hr', T=300.0, P=101325.0,
    price=price['Soybean'],
)

# CoverCress season wiring
u.C101.ins[0] = covercress_feed
covercress_sys._delete_path_cache()
covercress_sys._save_configuration()

# Soybean season wiring
u.C101.ins[0] = soybean_feed
soybean_sys = bst.System.from_units('soybean_sys', covercress_sys.units)
soybean_sys.set_tolerance(mol=1e-2, rmol=1e-3)
soybean_sys._delete_path_cache()
soybean_sys._save_configuration()

# ---------------------------------------------------------------------------
# Impact key (needed for BioSTEAM allocation API) -refer cane biorefinery
#  CovercressLCA already includes everything from CFs
# ---------------------------------------------------------------------------
GWP = 'GWP 100yr'
bst.settings.define_impact_indicator(key=GWP, units='kg*CO2e')

_BYPRODUCTS = [protein_isolate, naphtha_product, green_diesel, propane]

# ---------------------------------------------------------------------------
# Agile modes
# ---------------------------------------------------------------------------

@agile.operation_parameter(mode_dependent=True)
def set_feedstock_flow_rate(flow_rate, mode):
    # Clear solvent recycle each mode so E101/E102 stay solvable.
    # covercress_sys and soybean_sys share units — pin C101 to this mode's feed.
    mode.system.empty_recycles()
    feed = mode.feedstock
    feed.F_mass = float(flow_rate)
    u.C101.ins[0] = feed

covercress_mode = agile.operation_mode(
    system=covercress_sys, operating_hours=60 * 24,
    feedstock=covercress_feed, flow_rate=F_GATE_cc,
)
soybean_mode = agile.operation_mode(
    system=soybean_sys, operating_hours=270 * 24,
    feedstock=soybean_feed, flow_rate=F_GATE_soy,
)


def _make_mode_LCA(mode):
    feed = mode.feedstock
    feed_ID = 'Feedstock' if feed is covercress_feed else 'Soybean'
    SAF_IDs = [ID for ID in SAF.chemicals.IDs if SAF.imass[ID] > 1e-9]
    return CovercressLCA(
        system=mode.system,
        CFs=CFs,
        feedstock=feed,
        feedstock_ID=feed_ID,
        input_biogenic_carbon_streams=[feed],
        main_product=SAF,
        main_product_chemical_IDs=SAF_IDs,
        by_products=_BYPRODUCTS,
        boiler=BT,
        cooling_tower=CT,
        chilled_water_processing_units=[CWP] if CWP else [],
        has_turbogenerator=(BT.power_utility.production > 0) if BT else False,
        add_EOL_GWP=True,
    )


def _GWP_kg_per_h(mode):
    """kg CO2e/h = (kg CO2e/kg SAF) × (kg SAF/h)."""
    return float(_make_mode_LCA(mode).GWP) * float(SAF.F_mass)


def _FEC_kg_per_h(mode):
    """MJ/h = (MJ/kg SAF) × (kg SAF/h)."""
    return float(_make_mode_LCA(mode).FEC) * float(SAF.F_mass)


# Total annual inventory (used by get_allocation_CIs)
@agile.operation_metric(annualize=True)
def agile_GWP_yr(mode):
    return _GWP_kg_per_h(mode)


@agile.operation_metric(annualize=True)
def agile_FEC_yr(mode):
    return _FEC_kg_per_h(mode)


# --- GWP category metrics [kg CO2e/h] annualize  kg CO2e/yr 
@agile.operation_metric(annualize=True)
def covercress_feedstock_GWP_yr(mode):
    """kg CO2e/yr from CoverCress season feedstock only."""
    if mode.feedstock is not covercress_feed:
        return 0.0
    return float(_make_mode_LCA(mode).feedstock_GWP) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def soybean_feedstock_GWP_yr(mode):
    """kg CO2e/yr from Soybean season feedstock only."""
    if mode.feedstock is not soybean_feed:
        return 0.0
    return float(_make_mode_LCA(mode).feedstock_GWP) * float(SAF.F_mass)
@agile.operation_metric(annualize=True)
def citric_GWP_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.GWP_key).get('Citric_acid', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def hexane_GWP_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.GWP_key).get('Hexane', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def hydrogen_GWP_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.GWP_key).get('Hydrogen', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def Pt_GWP_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.GWP_key).get('Pt/Al2O3', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def NaOH_GWP_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.GWP_key).get('NaOH', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def enzyme_GWP_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.GWP_key).get('Enzyme',0) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def NG_steam_GWP_yr(mode):
    return float(_make_mode_LCA(mode).natural_gas_GWP) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def NG_drying_GWP_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.GWP_key).get('CH4', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def net_elec_GWP_yr(mode):
    return float(_make_mode_LCA(mode).net_electricity_GWP) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def direct_GWP_yr(mode):
    return float(_make_mode_LCA(mode).direct_non_biogenic_emissions_GWP) * float(SAF.F_mass)


# --- FEC category metrics [MJ/h]  annualize  MJ/yr ---
def _feed_fec_per_kg(lca):
    if hasattr(lca, 'feedstock_FEC'):
        return float(lca.feedstock_FEC)
    return float(
        lca.get_complex_feed_impact_by_ID(lca.FEC_key, lca.feedstock_ID)
        / lca.functional_quantity_per_h
    )

@agile.operation_metric(annualize=True)
def covercress_feedstock_FEC_yr(mode):
    if mode.feedstock is not covercress_feed:
        return 0.0
    return _feed_fec_per_kg(_make_mode_LCA(mode)) * float(SAF.F_mass)
@agile.operation_metric(annualize=True)
def soybean_feedstock_FEC_yr(mode):
    if mode.feedstock is not soybean_feed:
        return 0.0
    return _feed_fec_per_kg(_make_mode_LCA(mode)) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def citric_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.FEC_key).get('Citric_acid', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def hexane_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.FEC_key).get('Hexane', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def hydrogen_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.FEC_key).get('Hydrogen', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def Pt_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.FEC_key).get('Pt/Al2O3', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def NaOH_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.FEC_key).get('NaOH', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def enzyme_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.FEC_key).get('Enzyme', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def NG_steam_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_natural_gas_impact(lca.FEC_key)) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def NG_drying_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact_breakdown(lca.FEC_key).get('CH4', 0.) or 0.) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def net_elec_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_net_electricity_impact(lca.FEC_key)) * float(SAF.F_mass)


# --- net electricity [kW] annualize -> kWh/yr (production - consumption of each mode's system, x mode hours) ---
@agile.operation_metric(annualize=True)
def net_power_kWh_yr(mode):
    pu = mode.system.power_utility
    return float(pu.production - pu.consumption)

# --- total material impacts [per h] annualize -> per yr (all purchased materials, not only the listed categories) ---
@agile.operation_metric(annualize=True)
def material_GWP_yr(mode):
    return float(_make_mode_LCA(mode).material_GWP) * float(SAF.F_mass)

@agile.operation_metric(annualize=True)
def material_FEC_yr(mode):
    lca = _make_mode_LCA(mode)
    return float(lca.get_material_impact(lca.FEC_key)) * float(SAF.F_mass)


def get_agile_year_breakdown(impact='GWP'):
    """Agile-year category burdens [per kg SAF] via operation_metric (no manual C101)."""
    m_saf = float(agile.flow_rates[SAF])
    if m_saf <= 0:
        raise ValueError('agile.flow_rates[SAF] is 0; run agile.simulate() first')

    if impact == 'GWP':
        return {
            'covercress feedstock*': float(covercress_feedstock_GWP_yr()) / m_saf,
            'soybean feedstock':float(soybean_feedstock_GWP_yr()) / m_saf,
            
            'citric acid': float(citric_GWP_yr()) / m_saf,
            'hexane': float(hexane_GWP_yr()) / m_saf,
            'hydrogen': float(hydrogen_GWP_yr()) / m_saf,
            'platinum on alumina': float(Pt_GWP_yr()) / m_saf,
            'NaOH': float(NaOH_GWP_yr()) / m_saf,
            'enzyme': float(enzyme_GWP_yr()) / m_saf,
            'natural gas\n(for steam generation)': float(NG_steam_GWP_yr()) / m_saf,
            'natural gas\n(product drying)': float(NG_drying_GWP_yr()) / m_saf,
            'net electricity': float(net_elec_GWP_yr()) / m_saf,
            'direct non-biogenic\nemissions': float(direct_GWP_yr()) / m_saf,
        }
    # FEC
    return {
       'covercress feedstock*': float(covercress_feedstock_FEC_yr()) / m_saf,
       'soybean feedstock':float(soybean_feedstock_FEC_yr()) / m_saf,
       
        'hexane': float(hexane_FEC_yr()) / m_saf,
        'hydrogen': float(hydrogen_FEC_yr()) / m_saf,
        'platinum on alumina': float(Pt_FEC_yr()) / m_saf,
        'NaOH': float(NaOH_FEC_yr()) / m_saf,
        'enzyme': float(enzyme_FEC_yr()) / m_saf,
        'citric acid': float(citric_FEC_yr()) / m_saf, 
        'natural gas\n(for steam generation)': float(NG_steam_FEC_yr()) / m_saf,
        'natural gas\n(product drying)': float(NG_drying_FEC_yr()) / m_saf,
        'net electricity': float(net_elec_FEC_yr()) / m_saf,
        'direct non-biogenic\nemissions': 0.0,
    }




# CovercressLCA already knows the plant GWP (from the CFs dict).
#BioSTEAM’s get_net_impact / get_property_allocated_impact do not linked to CovercressLCA. (we need this to get_net_impact and get_property_allocated_impact)
# agile.define_process_impact(
#     key=GWP,
#     name='CovercressLCA',
#     basis='kg',
#     inventory=lambda: float(agile_GWP_yr()),   # kg CO2e / yrCovercressLCA already gives total GWP in kg CO₂e/yr, so we treat that whole number as the inventory:
#     CF=1.0, #1- because CF already in kgCo2/kg
# )
# kg CO2e / kg displaced product — #TODO update later expect for protein refer chrome-extension://efaidnbmnnnibpcajpcglclefindmkaj/https://www.epa.gov/sites/default/files/2015-07/documents/emission-factors_2014.pdf
protein_isolate.characterization_factors[GWP] = 7# avg from table 2 (refer excel ref) https://planet-a.com/wp-content/uploads/2023/03/Paleo-LCA_v1.pdf #for soy 
#https://carboncalculator.tech/us/blog/whey-vs-plant-protein-carbon-footprint whey from animal-15 and plant 3.2kgCo2/kgprotein
naphtha_product.characterization_factors[GWP] = 3.0 #3.0 ± 0.1 kg CO₂ per kg naphtha  refer chrome-extension://efaidnbmnnnibpcajpcglclefindmkaj/https://wwis totw.epa.gov/sites/default/files/2015-07/documents/emission-factors_2014.pdf
green_diesel.characterization_factors[GWP] = 3.21#
propane.characterization_factors[GWP] = 3  #2.98–3.06 kg CO₂ per kg propane refer:chrome-extension://efaidnbmnnnibpcajpcglclefindmkaj/https://www.epa.gov/sites/default/files/2015-07/documents/emission-factors_2014.pdf
PRODUCTS = [SAF, naphtha_product, green_diesel, propane, protein_isolate]
ENERGY_PRODUCTS = [SAF, naphtha_product, green_diesel, propane]
kJ_per_GGE = 114000.0
SAF_liquid_density = 0.78  # kg/L (same as TEA)



    # Hybrid (PRIMARY): protein displacement + energy among fuels
    # in hybrid we are considereing two types 1. displaced product -meal close to greet model(ref-LCA_theory, hybrid) 2. protein powder as displaced product
from biorefineries.covercress.chemicals_cc import (
    covercress_composition_wt, soybean_composition_wt,
)

OIL_IDS = ('OOO', 'LLL', 'LnLnLn', 'SSS', 'NHP','PPP')  # NHP only on CoverCress; ignored if missing

def _meal_frac(comp):
    total = sum(comp.values())
    oil = sum(comp.get(k, 0.0) for k in OIL_IDS)
    return (total - oil) / total

MEAL_FRAC_cc = _meal_frac(covercress_composition_wt)
MEAL_FRAC_soy = _meal_frac(soybean_composition_wt) #meal around 80 % close to greet meal refre LCA_theory -hybrid allocation source
@agile.operation_metric(annualize=True)
def covercress_protein_yr(mode):
    """kg/yr protein from CoverCress season only (SPI credit basis)."""
    if mode.feedstock is not covercress_feed:
        return 0.0
    return float(protein_isolate.F_mass)  # kg/h → × CC hours via annualize    
@agile.operation_metric(annualize=True)
def meal_seed_displacement_GWP_yr(mode):
    """kg CO2e/yr: meal- seed displacement (CoverCress or Soybean CF by mode)."""
    meal_kg_h = float(u.H103.outs[0].F_mass)
    if mode.feedstock is covercress_feed:
        return (meal_kg_h / MEAL_FRAC_cc) * CFs['GWP_100']['Feedstock']
    return (meal_kg_h / MEAL_FRAC_soy) * CFs['GWP_100']['Soybean']
def get_allocation_CIs():
    """SAF carbon intensities [kg CO2e/kg] under hybrid and sensitivity methods.

    Hybrid (primary): protein displacement credit, then energy allocation among
    ENERGY_PRODUCTS. Sensitivities: full displacement, mass, energy-only, economic.
    """
    GWP_total = float(agile_GWP_yr())
    GWP_coproducts = agile.get_total_products_impact(GWP)
    m = {p: agile.flow_rates.get(p, 0.0) for p in PRODUCTS}
    m_saf = m[SAF]
    m_all = sum(m.values())

    def GGE_yr(stream):
        if stream.F_mass <= 0:
            return 0.0
        return m[stream] * (stream.LHV / stream.F_mass) / kJ_per_GGE
    def LHV_MJ_yr(stream):
        if stream.F_mass <= 0:
            return 0.0
        # stream.LHV is kJ/hr for the stream; LHV/F_mass = kJ/kg
        return m[stream] * (stream.LHV / stream.F_mass) / 1000.0  # MJ/yr (same time basis as m)
    # Digestible-protein replacement vs SPI (your Step A / B)
    PROTEIN_CONTENT_CC = 0.939      # or 0.90; mid of 85–90%
    PROTEIN_DIGEST_CC  = 0.89 # for pennycress reefre-->Impact of extraction conditions and seed variety on the characteristics of pennycress (Thlaspi arvense) protein: a structure and function approach
    #Purified Salt-Extracted Pennycress Isolate (W-PcPI-Salt): 0.90 (90%)
    SPI_CONTENT        = 0.94
    SPI_DIGEST         = 0.95 # from web
    # protein_isolate.characterization_factors[GWP]             = 2.9       # kg CO2e / kg SPI (keep CF as market CI) #https://planet-a.com/wp-content/uploads/2023/03/Paleo-LCA_v1.pdf pg 16
    
    RR = (PROTEIN_CONTENT_CC * PROTEIN_DIGEST_CC) / (SPI_CONTENT * SPI_DIGEST)
    # RR ≈ 0.895
    
    # Annual protein isolate from full agile year (CoverCress + soybean seasons)
    m_protein = float(m[protein_isolate])
    # CoverCress-season only (previous basis):
    # m_protein = float(covercress_protein_yr())

    # Keep CF consistent for full-displacement / plots that read the CF:
    CF_protein =  RR*protein_isolate.characterization_factors[GWP]
    GWP_protein_credit = m_protein *  CF_protein
    GWP_after_protein = GWP_total - GWP_protein_credit
    # GWP_protein_credit = m_protein * CF_protein
    # GWP_after_protein = GWP_total - GWP_protein_credit
    # '''when we consider displaced product as seeds"
    # GWP_protein_credit = float(meal_seed_displacement_GWP_yr())
    # GWP_after_protein = GWP_total - GWP_protein_credit #according to me the GWP burden displaced is only for meal we have to include meal to protein CO2 emisions
    #discussion point is burden taken by meal to protien is 

    # GGE = {p: GGE_yr(p) for p in ENERGY_PRODUCTS}
    # GGE_tot = sum(GGE.values())
    # GWP_per_GGE_hybrid = GWP_after_protein / GGE_tot
    # GWP_SAF_hybrid_kg = GWP_per_GGE_hybrid * GGE[SAF] / m_saf
    # Full displacement: credit all co-products, remainder on SAF
    fuel_credit = sum(m[p] * p.characterization_factors[GWP] for p in ENERGY_PRODUCTS[1:])
    GWP_disp_total = GWP_total - GWP_protein_credit-fuel_credit
    GWP_SAF_displacement_kg = GWP_disp_total / m_saf
    GWP_SAF_displacement_L = GWP_SAF_displacement_kg * SAF_liquid_density

    # Mass allocation
    GWP_SAF_mass_kg = GWP_total / m_all

    # Energy-only allocation in GGE
    # GGE_energy = {p: GGE_yr(p) for p in ENERGY_PRODUCTS + [protein_isolate]}
    # GGE_energy_tot = sum(GGE_energy.values())
    # GWP_per_GGE = GWP_total / GGE_energy_tot
    # GWP_SAF_energy_kg = GWP_per_GGE * GGE_energy[SAF] / m_saf
    # Economic allocation
    sales = sum(m[p] * p.price for p in PRODUCTS if p.price and m[p] > 0)
    GWP_per_USD = GWP_total / sales
    GWP_SAF_economic_kg = GWP_per_USD * SAF.price

    LHV_MJ_per_kg = (SAF.LHV / SAF.F_mass) / 1000.0
    to_g_MJ = lambda kg_per_kg: kg_per_kg * 1000.0 / LHV_MJ_per_kg
    # Hybrid: protein credit, then energy share among fuels
    E = {p: LHV_MJ_yr(p) for p in ENERGY_PRODUCTS}
    E_tot = sum(E.values())
    GWP_per_MJ_hybrid = GWP_after_protein / E_tot
    GWP_SAF_hybrid_kg = GWP_per_MJ_hybrid * E[SAF] / m_saf
    # Energy-only allocation (all products with an LHV)
    E_all = {p: LHV_MJ_yr(p) for p in ENERGY_PRODUCTS + [protein_isolate]}
    E_all_tot = sum(E_all.values())
    GWP_per_MJ = GWP_total / E_all_tot
    GWP_SAF_energy_kg = GWP_per_MJ * E_all[SAF] / m_saf

    return {
    'hybrid': GWP_SAF_hybrid_kg,
    'displacement': GWP_SAF_displacement_kg,
    'mass': GWP_SAF_mass_kg,
    'energy': GWP_SAF_energy_kg,
    'economic': GWP_SAF_economic_kg,
    'GWP_total': GWP_total,
    'GWP_coproducts': GWP_coproducts,
    'GWP_protein_credit': GWP_protein_credit,
    'm_saf': m_saf,
    'm_all': m_all,
    'sales': sales,
    'E_tot': E_tot,              # fuels only (hybrid)
    'E_all_tot': E_all_tot,      # fuels + protein (energy allocation)
    'displacement_kg_L': GWP_SAF_displacement_L,
    'energy_kg_MJ': GWP_per_MJ,  # kg CO2e / MJ (energy-only basis)
    'economic_kg_USD': GWP_per_USD,
    'to_g_MJ': to_g_MJ,
}

def print_agile_lca():
    cis = get_allocation_CIs()
    to_g_MJ = cis['to_g_MJ']

    print(f'GWP_total      : {cis["GWP_total"]:.0f} kg CO2e/yr')
    print(f'GWP_coproducts : {cis["GWP_coproducts"]:.0f} kg CO2e/yr')
    print(
        f'SAF            : {cis["m_saf"]/1e6:.3f} Mkg/yr  '
        f'({cis["m_saf"]/SAF_liquid_density/1e6:.3f} ML/yr)'
    )
    print(f'sales          : ${cis["sales"]/1e6:.3f} MM$/yr')
    print(f'E_tot (fuels)  : {cis["E_tot"]/1e6:.3f} TJ/yr  ({cis["E_tot"]:.0f} MJ/yr)')
    print(f'E_all_tot      : {cis["E_all_tot"]/1e6:.3f} TJ/yr  ({cis["E_all_tot"]:.0f} MJ/yr)')
    print()
    print('--- Allocation intensities ---')
    print(f'Displacement   : {cis["displacement_kg_L"]:.3f} kg CO2e / L SAF')
    print(f'Energy         : {cis["energy_kg_MJ"]:.6f} kg CO2e / MJ')
    print(f'Economic       : {cis["economic_kg_USD"]:.4f} kg CO2e / USD')
    print()
    print('--- SAF CI (kg/kg and g/MJ) ---')
    print(f'{"Method":20s}  {"kg/kg":>8s}  {"g/MJ":>8s}')
    print(f'{"Hybrid (primary)":20s}  {cis["hybrid"]:8.3f}  {to_g_MJ(cis["hybrid"]):8.1f}')
    print(f'{"Displacement":20s}  {cis["displacement"]:8.3f}  {to_g_MJ(cis["displacement"]):8.1f}')
    print(f'{"Mass":20s}  {cis["mass"]:8.3f}  {to_g_MJ(cis["mass"]):8.1f}')
    print(f'{"Energy":20s}  {cis["energy"]:8.3f}  {to_g_MJ(cis["energy"]):8.1f}')
    print(f'{"Economic":20s}  {cis["economic"]:8.3f}  {to_g_MJ(cis["economic"]):8.1f}')

    return cis

# ===========================================================================
# 1) Simulate
# ===========================================================================
print('Simulating agile year (CoverCress 60 d + Soybean 200 d)...')
# covercress_sys.empty_recycles()
# soybean_sys.empty_recycles()
# agile.simulate()
# print(f'Agile operating hours: {agile.operating_hours:.0f} h/yr')

# ===========================================================================
# 2) LCA
# ===========================================================================


# ===========================================================================
# 3) TEA
# ===========================================================================




OSBL_units = bst.get_OSBL(covercress_sys.cost_units)
saf_tea = create_cellulosic_ethanol_tea(agile, OSBL_units=OSBL_units)
saf_tea.IRR = 0.10
saf_tea.income_tax = 0.21
saf_tea.duration = (2016, 2046)
d_cc, d_soy = 60, 200
saf_tea.operating_days = d_cc + d_soy 




F_GATE = (F_GATE_cc * d_cc + F_GATE_soy * d_soy) / (d_cc + d_soy)
# get_flow_dry_tpd = lambda: F_GATE * 24 / 907.185
def get_labor_cost(base_labor=3_212_962, base_tpd=2205):
    """Labor scaled from the 2,205 t/d reference plant; labor grows much slower than capacity."""
    design_flow = max(covercress_mode.flow_rate, soybean_mode.flow_rate)   # plant is sized for the larger mode
    tpd = design_flow * 24 / 907.185
    return base_labor * (tpd / base_tpd) # for  min 2205 tonsper day labour cost is 3212962 so then we calcute for the system

saf_tea.labor_cost = get_labor_cost()
# saf_tea.labor_cost = 3_212_962 * get_flow_dry_tpd() / 2205
if BT is not None:
    saf_tea.boiler_turbogenerator = BT
num_sims = 3
num_solve_tea = 3
covercress_sys.empty_recycles()
soybean_sys.empty_recycles()
for _ in range(num_sims):
    agile.simulate()
lca_results = print_agile_lca()
def set_market_prices():
    covercress_feed.price = price['Feedstock']
    soybean_feed.price = price['Soybean']
    SAF.price = price['SAF']
    protein_isolate.price = price['protein_isolate']
    naphtha_product.price = price['Naptha']
    green_diesel.price = price['Green_diesel']
    propane.price = price['Propane']
    if BT is not None:
        BT.natural_gas_price = price['Natural gas']
        if len(BT.ins) > 4:
            BT.ins[4].price = price['Lime']


# baseline
def saf_price_per_L(p_kg, rho=SAF_liquid_density):
    return p_kg * rho
set_market_prices()
    

MSP_SAF_kg = saf_tea.solve_price(SAF)
# MSP_SAF_kg = SAF.price
LHV_kJ_per_kg = SAF.LHV / SAF.F_mass
MSP_SAF_GGE = MSP_SAF_kg * kJ_per_GGE / LHV_kJ_per_kg
MSP_SAF_L = MSP_SAF_kg * SAF_liquid_density

set_market_prices()
MFPP_CC = saf_tea.solve_price(covercress_feed)
MFPP_SOY = saf_tea.solve_price(soybean_feed)


# BioSTEAM pattern (cane, abm): solve_price returns the break-even price without changing stream.price,
# so all products stay at market price for MFPP and economic allocation
# MSP_SAF_kg = saf_tea.solve_price(SAF)
# MSP_SAF_L = saf_price_per_L(MSP_SAF_kg)

print('\n========== TEA SUMMARY ==========')
print(f'FCI      : ${saf_tea.FCI/1e6:.2f} MM$')
print(f'AOC      : ${saf_tea.AOC/1e6:.2f} MM$/yr')
print(f'SAF MPSP : ${MSP_SAF_L:.4f}/L  (${MSP_SAF_GGE:.4f}/GGE)')

# MFPP_CC = saf_tea.solve_price(covercress_feed)    # SAF and co-products at market price
# MFPP_SOY = saf_tea.solve_price(soybean_feed)

print(f'MFPP CC  : ${MFPP_CC:.4f}/kg')
print(f'MFPP Soy : ${MFPP_SOY:.4f}/kg')

cc_tea.setup(covercress_sys, saf_tea, BT)
cc_tea.TEA_breakdown(print_output=True, fractions=False)

print('\n========== DONE ==========')
print(f'SAF MPSP : ${MSP_SAF_L:.4f}/L  (${MSP_SAF_kg:.4f}/kg)  (${MSP_SAF_GGE:.3f}/GGE)')
to_g = lca_results['to_g_MJ']
print(
    f'CI hybrid/disp/mass/energy/economic [g CO2e/MJ]: '
    f'{to_g(lca_results["hybrid"]):.1f} / {to_g(lca_results["displacement"]):.1f} / '
    f'{to_g(lca_results["mass"]):.1f} / {to_g(lca_results["energy"]):.1f} / '
    f'{to_g(lca_results["economic"]):.1f}'
)
cc_tea.plot_breakdown(path='covercress_TEA_breakdown_agile_alkaline.png', fraction=True, show=True)
cc_tea.export_excel('covercress_TEA_breakdown_agile_alkaline_abs.xlsx', fraction=True)
cc_tea.export_excel('covercress_TEA_breakdown_agile_alkaline_fractions.xlsx', fraction=True)
# from collections import defaultdict

# modes = [covercress_mode, soybean_mode]

# # Use the biomass components in either feedstock composition.
# component_IDs = (
#     set(covercress_composition_wt)
#     | set(soybean_composition_wt)
# )
# component_IDs.discard("Water")
# component_IDs.add("Phosphatidylinositol")

# annual_mass = defaultdict(float)
# annual_feed = 0.0
# annual_hours = 0.0

# for mode in modes:
#     mode.simulate()

#     m510 = next(unit for unit in mode.system.units if unit.ID == "M510")
#     boiler_waste = m510.outs[0]
#     hours = mode.operating_hours

#     for ID in component_IDs:
#         annual_mass[ID] += boiler_waste.imass[ID] * hours

#     annual_feed += mode.feedstock.F_mass * hours
#     annual_hours += hours

# print("Agile average flowrates in M510 (mass units/hr):")
# for ID, mass_per_year in sorted(annual_mass.items()):
#     average_rate = mass_per_year / annual_hours
#     if average_rate > 0:
#         print(f"{ID}: {average_rate:.6f}")

# total_unconverted_rate = sum(annual_mass.values()) / annual_hours
# feed_rate = annual_feed / annual_hours

# print(f"\nTotal unconverted-material rate: {total_unconverted_rate:.6f}")
# print(f"Weighted-average feed rate: {feed_rate:.6f}")
# print(f"Unconverted material / feed: {100 * total_unconverted_rate / feed_rate:.2f}%")