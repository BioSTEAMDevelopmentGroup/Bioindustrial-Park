#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Residual GWP and protein carbon intensity for an agile CoverCress + soybean system.

1. Total system GWP [kg CO2e/yr] from CovercressLCA, per operation mode and annual.
2. Fossil-fuel displacement credit for every fuel product (SAF, green diesel,
   naphtha, propane) using fossil comparator CIs.
3. Residual GWP = total GWP - fuel credits  [kg CO2e/yr].
4. Residual assigned to the protein co-product (CoverCress + soybean seasons)
   by mass allocation -> kg CO2e per kg protein.

Usage:
    python agile_residual_GWP_protein_CI.py                       # system_agile
    python agile_residual_GWP_protein_CI.py system_agile_alkaline
    python agile_residual_GWP_protein_CI.py system_agile_meal
"""

import sys
import importlib

# Fossil comparators: CI [g CO2e/MJ], LHV [MJ/kg]
FOSSIL_COMPARATORS = {
    'Conventional jet fuel':    (89.43, 43.0),
    'Conventional diesel':      (105.76, 43.0),
    'Naphtha (gasoline proxy)': (100.60, 44.5),
    'Fossil propane (LPG)':     (81.43, 46.4),
}

# Fuel product stream name in system module -> displaced fossil comparator
FUEL_TO_COMPARATOR = {
    'SAF':             'Conventional jet fuel',
    'green_diesel':    'Conventional diesel',
    'naphtha_product': 'Naphtha (gasoline proxy)',
    'propane':         'Fossil propane (LPG)',
}


def comparator_factors():
    """kg CO2e/kg fuel and g CO2e/kg fuel for each fossil comparator."""
    out = {}
    for name, (ci_g_MJ, lhv_MJ_kg) in FOSSIL_COMPARATORS.items():
        g_per_kg = ci_g_MJ * lhv_MJ_kg
        out[name] = {
            'CI_g_MJ': ci_g_MJ,
            'LHV_MJ_kg': lhv_MJ_kg,
            'g_per_kg': g_per_kg,
            'kg_per_kg': g_per_kg / 1000.0,
        }
    return out


def register_season_protein_CI(mod, protein):
    """Register annualized per-season residual GWP and protein metrics on mod.agile.

    Must be called before the agile year is simulated. Returns getters for
    (CoverCress-season CI, soybean-season CI) in kg CO2e per kg protein.
    """
    factors = comparator_factors()
    fuels = [(getattr(mod, ID), factors[comp]['kg_per_kg'])
             for ID, comp in FUEL_TO_COMPARATOR.items()]
    cc_feed = mod.covercress_feed

    def residual_kg_h(mode):
        return float(mod._GWP_kg_per_h(mode)) - sum(float(s.F_mass) * f for s, f in fuels)

    agile = mod.agile
    cc_residual = agile.operation_metric(
        lambda mode: residual_kg_h(mode) if mode.feedstock is cc_feed else 0.0, annualize=True)
    soy_residual = agile.operation_metric(
        lambda mode: residual_kg_h(mode) if mode.feedstock is not cc_feed else 0.0, annualize=True)
    cc_protein = agile.operation_metric(
        lambda mode: float(protein.F_mass) if mode.feedstock is cc_feed else 0.0, annualize=True)
    soy_protein = agile.operation_metric(
        lambda mode: float(protein.F_mass) if mode.feedstock is not cc_feed else 0.0, annualize=True)

    ratio = lambda num, den: num() / den() if den() else float('nan')
    return (lambda: ratio(cc_residual, cc_protein),
            lambda: ratio(soy_residual, soy_protein))


def protein_stream(mod):
    if hasattr(mod, 'protein_isolate'):
        return 'protein_isolate', mod.protein_isolate
    return 'meal', mod.meal


def mode_label(mod, mode):
    return 'CoverCress' if mode.feedstock is mod.covercress_feed else 'Soybean'


def run(module_name='system_agile'):
    mod = importlib.import_module(f'biorefineries.covercress.{module_name}')
    agile = mod.agile
    fuels = {ID: getattr(mod, ID) for ID in FUEL_TO_COMPARATOR}
    protein_ID, protein = protein_stream(mod)
    factors = comparator_factors()

    # --- Per-mode inventory (kg/h x h = kg/yr) ---------------------------
    per_mode = {}
    for mode in agile.operation_modes:
        mode.simulate()
        hours = mode.operating_hours
        label = mode_label(mod, mode)
        per_mode[label] = {
            'hours': hours,
            'GWP_kg_h': float(mod._GWP_kg_per_h(mode)),
            'GWP_kg_yr': float(mod._GWP_kg_per_h(mode)) * hours,
            'fuel_kg_yr': {ID: float(s.F_mass) * hours for ID, s in fuels.items()},
            'protein_kg_yr': float(protein.F_mass) * hours,
        }

    # Re-run the full agile year so annual metrics / flow_rates are consistent.
    agile.simulate()
    GWP_total_agile = float(mod.agile_GWP_yr())
    GWP_total_modes = sum(v['GWP_kg_yr'] for v in per_mode.values())

    # --- Unit consistency checks ------------------------------------------
    checks = []
    def check(name, a, b, rtol=1e-3):
        ok = abs(a - b) <= rtol * max(abs(a), abs(b), 1.0)
        checks.append((name, a, b, ok))

    check('Total GWP [kg CO2e/yr]: sum of modes vs agile_GWP_yr', GWP_total_modes, GWP_total_agile)
    for ID, s in fuels.items():
        check(f'{ID} [kg/yr]: sum of modes vs agile.flow_rates',
              sum(v['fuel_kg_yr'][ID] for v in per_mode.values()),
              float(agile.flow_rates.get(s, 0.0)))
    check(f'{protein_ID} [kg/yr]: sum of modes vs agile.flow_rates',
          sum(v['protein_kg_yr'] for v in per_mode.values()),
          float(agile.flow_rates.get(protein, 0.0)))
    for name, f in factors.items():
        check(f'{name}: CI x LHV vs table g/kg', f['g_per_kg'],
              {'Conventional jet fuel': 3845.49, 'Conventional diesel': 4547.68,
               'Naphtha (gasoline proxy)': 4476.70, 'Fossil propane (LPG)': 3778.35}[name],
              rtol=1e-4)

    # --- Fuel displacement credits and residual, per mode and annual -------
    def credits_for(fuel_kg_yr):
        rows = {}
        for ID, kg in fuel_kg_yr.items():
            f = factors[FUEL_TO_COMPARATOR[ID]]
            rows[ID] = {
                'comparator': FUEL_TO_COMPARATOR[ID],
                'fuel_kg_yr': kg,
                'kg_CO2e_per_kg': f['kg_per_kg'],
                'g_CO2e_per_kg': f['g_per_kg'],
                'credit_kg_CO2e_yr': kg * f['kg_per_kg'],
                'credit_g_CO2e_yr': kg * f['g_per_kg'],
            }
        return rows

    results = {}
    for label, v in per_mode.items():
        cr = credits_for(v['fuel_kg_yr'])
        credit = sum(r['credit_kg_CO2e_yr'] for r in cr.values())
        residual = v['GWP_kg_yr'] - credit
        results[label] = {
            'GWP_kg_yr': v['GWP_kg_yr'],
            'credits': cr,
            'credit_total_kg_yr': credit,
            'residual_kg_yr': residual,
            'protein_kg_yr': v['protein_kg_yr'],
            'protein_CI_kg_kg': residual / v['protein_kg_yr'] if v['protein_kg_yr'] else float('nan'),
        }

    annual_fuel = {ID: float(agile.flow_rates.get(s, 0.0)) for ID, s in fuels.items()}
    cr = credits_for(annual_fuel)
    credit = sum(r['credit_kg_CO2e_yr'] for r in cr.values())
    residual = GWP_total_agile - credit
    m_protein_cc = per_mode['CoverCress']['protein_kg_yr']
    m_protein_soy = per_mode['Soybean']['protein_kg_yr']
    m_protein = m_protein_cc + m_protein_soy
    protein_CI = residual / m_protein
    results['Annual (agile)'] = {
        'GWP_kg_yr': GWP_total_agile,
        'credits': cr,
        'credit_total_kg_yr': credit,
        'residual_kg_yr': residual,
        'protein_kg_yr': m_protein,
        'protein_CI_kg_kg': protein_CI,
        # Mass allocation of the annual residual between CC and soy protein
        'residual_to_CC_protein_kg_yr': residual * m_protein_cc / m_protein,
        'residual_to_soy_protein_kg_yr': residual * m_protein_soy / m_protein,
    }

    report(module_name, protein_ID, factors, checks, per_mode, results)
    return results


def report(module_name, protein_ID, factors, checks, per_mode, results):
    print(f'\n================ {module_name}: residual GWP & {protein_ID} CI ================')

    print('\n--- Fossil comparators ---')
    print(f'{"Fuel comparator":26s} {"g/MJ":>8s} {"MJ/kg":>7s} {"g CO2e/kg":>10s} {"kg CO2e/kg":>11s}')
    for name, f in factors.items():
        print(f'{name:26s} {f["CI_g_MJ"]:8.2f} {f["LHV_MJ_kg"]:7.1f} {f["g_per_kg"]:10.2f} {f["kg_per_kg"]:11.4f}')

    print('\n--- Unit checks ---')
    for name, a, b, ok in checks:
        print(f'[{"OK" if ok else "MISMATCH"}] {name}: {a:,.4g} vs {b:,.4g}')

    print('\n--- Operation modes ---')
    for label, v in per_mode.items():
        print(f'{label:10s}: {v["hours"]:.0f} h/yr, GWP {v["GWP_kg_h"]:,.1f} kg CO2e/h '
              f'-> {v["GWP_kg_yr"]:,.0f} kg CO2e/yr')

    for label, r in results.items():
        print(f'\n--- {label} ---')
        print(f'Total GWP            : {r["GWP_kg_yr"]:,.0f} kg CO2e/yr')
        print(f'{"fuel":16s} {"displaces":26s} {"kg/yr":>14s} {"kg CO2e/kg":>11s} '
              f'{"credit kg CO2e/yr":>18s} {"credit g CO2e/yr":>18s}')
        for ID, c in r['credits'].items():
            print(f'{ID:16s} {c["comparator"]:26s} {c["fuel_kg_yr"]:14,.0f} {c["kg_CO2e_per_kg"]:11.4f} '
                  f'{c["credit_kg_CO2e_yr"]:18,.0f} {c["credit_g_CO2e_yr"]:18,.4g}')
        print(f'Fuel credit total    : {r["credit_total_kg_yr"]:,.0f} kg CO2e/yr')
        print(f'Residual GWP         : {r["residual_kg_yr"]:,.0f} kg CO2e/yr')
        print(f'{protein_ID:20s} : {r["protein_kg_yr"]:,.0f} kg/yr')
        print(f'{protein_ID} CI : {r["protein_CI_kg_kg"]:.4f} kg CO2e/kg')
        if 'residual_to_CC_protein_kg_yr' in r:
            print(f'  mass-allocated residual -> CC protein  : {r["residual_to_CC_protein_kg_yr"]:,.0f} kg CO2e/yr')
            print(f'  mass-allocated residual -> soy protein : {r["residual_to_soy_protein_kg_yr"]:,.0f} kg CO2e/yr')


if __name__ == '__main__':
    run(sys.argv[1] if len(sys.argv) > 1 else 'system_agile')
