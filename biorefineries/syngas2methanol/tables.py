# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Spreadsheets of the conversion of palm oil mill effluent (POME) and empty
fruit bunches (EFB) to crude methanol for the POME only and POME and EFB
scenarios.

"""
import os
import pandas as pd
import biosteam as bst
from biorefineries import syngas2methanol as s2m
from biorefineries.tea.cellulosic_ethanol_tea import foc_table, capex_table
from thermosteam.utils import array_roundsigfigs

__all__ = (
    'save_all_tables',
    'save_system_report',
    'save_feedstock_composition',
    'save_detailed_expenditure_tables',
    'save_detailed_life_cycle_tables',
    'save_water_material_balance_table',
)

folder = os.path.join(os.path.dirname(__file__), 'results')
os.makedirs(folder, exist_ok=True)
scenarios = {
    # 'POME': False,
    'POME and EFB': True,
}
monetary_units = ('SGD', 1 / s2m.SGD_to_USD) # SGD per USD

def save_all_tables():
    save_system_report()
    save_feedstock_composition()
    save_detailed_expenditure_tables()
    save_detailed_life_cycle_tables()
    save_water_material_balance_table()

def save_feedstock_composition():
    biorefinery = s2m.Biorefinery(EFB=True)
    compositions = []
    for feedstock in (biorefinery.POME, biorefinery.EFB):
        df = feedstock._info(
            'cwt', T=None, P=None, flow=None,
            composition=None, N=100, IDs=None,
            sort=False, df=True
        )
        composition = df.loc['Composition [%]']
        composition.columns = [f'{feedstock.ID}\ncomposition [%]']
        compositions.append(composition)
    file = os.path.join(folder, 'feedstock_composition.xlsx')
    pd.concat(compositions, axis=1).fillna(0).to_excel(file)

def save_system_report():
    for name, EFB in scenarios.items():
        br = s2m.Biorefinery(EFB=EFB)
        br.crude_methanol.price = br.tea.solve_price(br.crude_methanol)
        filename = f'{name.replace(" ", "_")}_detailed_report.xlsx'
        file = os.path.join(folder, filename)
        br.system.save_report(file, monetary_units=monetary_units)

def save_detailed_expenditure_tables(sigfigs=3):
    file = os.path.join(folder, 'expenditures.xlsx')
    writer = pd.ExcelWriter(file)
    biorefineries = [s2m.Biorefinery(EFB=EFB) for EFB in scenarios.values()]
    for biorefinery in biorefineries:
        crude_methanol = biorefinery.crude_methanol
        crude_methanol.price = biorefinery.tea.solve_price(crude_methanol)
    systems = [i.system for i in biorefineries]
    teas = [i.tea for i in biorefineries]
    names = [*scenarios]
    tables = {
        'VOC': bst.report.voc_table(systems, 'crude_methanol', names, with_products=True, monetary_units=monetary_units),
        'FOC': foc_table(teas, names, monetary_units=monetary_units),
        'CAPEX': capex_table(teas, names, monetary_units=monetary_units),
    }
    tables['FOC'].loc['Labor burden', 'Notes'] = f'{teas[0].labor_burden:.0%} of labor salary (laboratory)'
    for key, table in tables.items():
        values = array_roundsigfigs(table.to_numpy(copy=True), sigfigs=sigfigs, inplace=True)
        for i, column in enumerate(table):
            table[column] = values[:, i]
        table.to_excel(writer, sheet_name=key)
    writer.close()
    return tables

def save_detailed_life_cycle_tables(sigfigs=3):
    file = os.path.join(folder, 'life_cycle.xlsx')
    writer = pd.ExcelWriter(file)
    biorefineries = [s2m.Biorefinery(EFB=EFB) for EFB in scenarios.values()]
    systems = [i.system for i in biorefineries]
    products = [i.crude_methanol for i in biorefineries]
    names = [*scenarios]
    tables = {
        'Inventory': bst.report.lca_inventory_table(systems, 'GWP', products, system_names=names),
        'Characterization factors': bst.report.lca_characterization_factor_table(systems, 'GWP'),
        'GWP contributions': bst.report.lca_displacement_allocation_table(systems, 'GWP', products, system_names=names),
    }
    for key, table in tables.items():
        values = array_roundsigfigs(table.to_numpy(copy=True), sigfigs=sigfigs, inplace=True)
        for i, column in enumerate(table):
            table[column] = values[:, i]
        table.to_excel(writer, sheet_name=key)
    writer.close()
    return tables

def save_water_material_balance_table():
    file = os.path.join(folder, 'water_mass_balance.xlsx')
    writer = pd.ExcelWriter(file)
    tables = {
        f'{name} water balance': bst.report.water_mass_balance_table(
            s2m.Biorefinery(EFB=EFB).system
        )
        for name, EFB in scenarios.items()
    }
    for key, table in tables.items():
        values = array_roundsigfigs(table.to_numpy(copy=True), sigfigs=3, inplace=True)
        for i, column in enumerate(table):
            table[column] = values[:, i]
        table.to_excel(writer, sheet_name=key)
    writer.close()
    return tables
