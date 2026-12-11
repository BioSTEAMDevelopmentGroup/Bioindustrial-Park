# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Thermodynamic property package for the conversion of palm oil mill
sidestreams (POME and EFB) to crude methanol.

Feedstocks are simplified to glucan (cellulose), xylan (hemicellulose),
lignin, palm olein, ash, and water.

"""
import biosteam as bst
import thermosteam as tmo
from thermosteam import functional as fn

__all__ = (
    'create_thermo',
)

def create_palm_olein():
    # Palm olein is mostly palmitic and oleic triglycerides;
    # assume properties of tripalmitin (as a nonvolatile liquid).
    model = tmo.Chemical('Tripalmitin').at_state(phase='l', copy=True)
    Hf_triolein = -1776e3 # J/mol
    MW_triolein = 885.43 # g/mol
    palm_olein = tmo.Chemical(
        'PalmOlein', search_db=False, phase='l', phase_ref='l',
        formula=model.formula,
        Hf=Hf_triolein * model.MW / MW_triolein, # Assume same as triolein on a weight basis
    )
    palm_olein.V.add_model(fn.rho_to_V(rho=900, MW=palm_olein.MW))
    palm_olein.Cn.add_model(model.Cp(298.15) * palm_olein.MW)
    palm_olein.copy_models_from(model, ['mu', 'sigma', 'kappa'])
    return palm_olein

def create_thermo():
    """
    Return a Thermo object with the Peng Robinson property package.

    Examples
    --------
    >>> from biorefineries.syngas2methanol import create_chemicals
    >>> thermo = create_thermo()
    >>> thermo.chemicals
    CompiledChemicals([Water, CH4, CO2, CO, H2, Methanol, O2, N2, PalmOlein, Cellulose, Hemicellulose, Lignin, Ash])

    """
    solids = bst.Chemicals(
        ['Cellulose', 'Hemicellulose', 'Lignin', 'Ash'], db='BioSTEAM'
    )
    chemicals = bst.Chemicals([
        'Water', 'CH4', 'CO2', 'CO', 'H2', 'Methanol', 'O2', 'N2',
        create_palm_olein(), *solids,
    ])
    for chemical in chemicals: chemical.default()
    chemicals.compile()
    chemicals.set_alias('Water', 'H2O')
    chemicals.set_alias('Cellulose', 'Glucan')
    chemicals.set_alias('Hemicellulose', 'Xylan')
    chemicals.define_group('Organics', ['Glucan', 'Xylan', 'Lignin', 'PalmOlein'])
    return bst.Thermo(chemicals, pkg='PR')
