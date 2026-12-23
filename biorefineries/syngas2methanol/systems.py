# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Systems for the conversion of palm oil mill effluent (POME) and empty
fruit bunches (EFB) to crude methanol:

* Area 100: POME to syngas (anaerobic digestion and electrified biogas reforming).
* Area 200: EFB to syngas (microwave drying and gasification).
* Area 300: Syngas to crude methanol (methanol synthesis loop and flash).

"""
import numpy as np
import biosteam as bst
from . import units
from .settings import (
    POME_flow, EFB_flow, EFB_moisture, steam_to_biogas,
    EFB_price, methanol_price, steam_GWP,
)
bst.IsentropicTurbine.ticket_name = 'K'

__all__ = (
    'POME_solids_composition',
    'EFB_dry_composition',
    'chemical_oxygen_demand',
    'set_POME_composition',
    'set_EFB_composition',
    'create_POME_to_syngas_system',
    'create_EFB_to_syngas_system',
    'create_methanol_synthesis_system',
    'create_system',
)

syngas_pressure = 7e5 # Pa; reformer outlet
reformer_feed_pressure = 8e5 # Pa
T_preheat = 823.15 # K; reformer and gasifier feeds

# Inlets of the POME to syngas system
POME_kwargs = dict(ID='POME', T=308.15)
steam_kwargs = dict(ID='steam', phase='g', T=406.7, P=3e5) # Back pressure steam from mill

# %% Feedstock compositions

# POME is 95-96% water and 4-5% total solids, with ~4,000 mg/L oil and
# grease (0.6-0.7%) and suspended solids of mostly mesocarp debris;
# ash is 9-30% and protein 10-15% of the dry matter.
# Soluble carbohydrates and protein are lumped with glucan and xylan.
# The solids content is set by the chemical oxygen demand (COD).
# https://feedipedia.review.fao.org/node/15395
# https://bioresources.cnr.ncsu.edu/BioRes_10/BioRes_10_4_7591_WanSharifudin_SMBTSB_Invest_Presence_Residual_Oil_Solid_Particles_7053.pdf
POME_solids_composition = dict( # wt fraction of total solids
    Glucan=0.30,
    Xylan=0.22,
    Lignin=0.23,
    PalmOlein=0.10,
    Ash=0.15,
)

# EFB is ~44-56% cellulose, 29-31% hemicellulose, and 14-15% lignin
# (lignocellulose basis), with 3.5-7.5% ash and 3-7% residual oil
# (dry basis), and 55-60% moisture.
# https://bioresources.cnr.ncsu.edu/resources/the-physicochemical-characteristics-of-residual-oil-and-fibers-from-oil-palm-empty-fruit-bunches/
# https://bioresources.cnr.ncsu.edu/wp-content/uploads/2022/03/BioRes_17_2_2727_Hendrasetiafitri_SK_Effects_Pretreatm_Chem_Thermal_Convers_OPEFB_19822-1.pdf
EFB_dry_composition = dict( # wt fraction of dry matter
    Glucan=0.42,
    Xylan=0.27,
    Lignin=0.20,
    PalmOlein=0.05,
    Ash=0.06,
)

def chemical_oxygen_demand(chemical):
    """Return the chemical oxygen demand of a chemical [kg-O2/kg]."""
    atoms = chemical.atoms
    O2 = atoms.get('C', 0) + atoms.get('H', 0) / 4 - atoms.get('O', 0) / 2 # mol-O2 / mol
    return O2 * 31.998 / chemical.MW

def set_POME_composition(POME, COD=80000, F_mass=POME_flow):
    """
    Set the composition of POME given its chemical oxygen demand (COD)
    [mg/L], assuming a density of 1 kg/L.

    """
    chemicals = POME.chemicals
    IDs, fractions = zip(*POME_solids_composition.items())
    solids_COD = sum([x * chemical_oxygen_demand(chemicals[i]) for i, x in zip(IDs, fractions)])
    solids = 1e-6 * COD / solids_COD # kg-solids / kg-POME
    POME.empty()
    POME.imass[IDs] = F_mass * solids * np.array(fractions)
    POME.imass['Water'] = F_mass * (1 - solids)

def set_EFB_composition(EFB, moisture=EFB_moisture, F_mass=EFB_flow):
    """Set the composition of EFB given its moisture content."""
    IDs, fractions = zip(*EFB_dry_composition.items())
    EFB.empty()
    EFB.imass[IDs] = F_mass * (1 - moisture) * np.array(fractions)
    EFB.imass['Water'] = F_mass * moisture

# %% Systems

@bst.SystemFactory(
    ID='POME_to_syngas_sys',
    ins=[POME_kwargs, steam_kwargs],
    outs=['syngas', 'digestate', 'condensate'],
)
def create_POME_to_syngas_system(ins, outs):
    """
    Create a system that converts POME into syngas through anaerobic
    digestion and electrified bi-reforming of biogas. The compressed biogas
    and the steam are preheated before reforming.

    """
    POME, steam = ins
    syngas, digestate, condensate = outs
    if POME.isempty(): set_POME_composition(POME)
    steam.set_CF('GWP', steam_GWP)
    digester = units.AnaerobicDigester(
        ins=POME, outs=['biogas', digestate],
    )
    compressor = bst.MultistageCompressor(
        ins=digester-0, pr=(reformer_feed_pressure / 101325) ** 0.5,
        n_stages=2, eta=0.70,
    )
    biogas_preheater = bst.HXutility(ins=compressor-0, T=T_preheat)
    steam_preheater = bst.HXutility(ins=steam, T=T_preheat)
    reformer = units.ElectrifiedReformer(
        ins=[biogas_preheater-0, steam_preheater-0], P=syngas_pressure,
    )

    @reformer.add_specification(run=True)
    def adjust_steam_flow():
        biogas = digester.outs[0]
        steam.imass['Water'] = steam_to_biogas * biogas.F_mol * units.V_normal # kg / hr
        steam_preheater.run()

    bst.Flash(ins=reformer-0, outs=[syngas, condensate], T=313.15, P=reformer.P)

@bst.SystemFactory(
    ID='EFB_to_syngas_sys',
    ins=[dict(ID='EFB', price=EFB_price), dict(ID='air', phase='g')],
    outs=['syngas', 'biochar', 'condensate', 'flue_gas', 'ash'],
)
def create_EFB_to_syngas_system(ins, outs):
    """
    Create a system that converts EFB into syngas through microwave drying
    and gasification with the steam recovered from drying. Part of the dried
    EFB is burned to heat the gasifier. The steam is preheated before
    gasification.

    """
    EFB, air = ins
    syngas, biochar, condensate, flue_gas, ash = outs
    if EFB.isempty(): set_EFB_composition(EFB)
    dryer = units.MicrowaveDryer(ins=EFB)
    steam_preheater = bst.HXutility(ins=dryer-1, T=T_preheat)
    gasifier = units.EFBGasifier(
        ins=[dryer-0, steam_preheater-0, air],
        outs=['', biochar, flue_gas, ash],
    )
    flash = bst.Flash(ins=gasifier-0, outs=['', condensate], T=313.15, P=101325)
    bst.MultistageCompressor(
        ins=flash-0, outs=syngas, pr=(syngas_pressure / 101325) ** 0.5,
        n_stages=2, eta=0.70,
    )

@bst.SystemFactory(
    ID='methanol_synthesis_sys',
    ins=['POME_syngas', 'EFB_syngas'],
    outs=[dict(ID='crude_methanol', price=methanol_price), 'purge_gas'],
)
def create_methanol_synthesis_system(ins, outs):
    """
    Create a system that converts syngas into crude methanol (methanol and
    water) in a methanol synthesis loop. A turbine recovers power from the
    high pressure effluent before a flash. The gas left after methanol
    condensation (mostly CO2) is flared.

    """
    crude_methanol, purge_gas = outs
    mixer = bst.Mixer(ins=ins)
    synthesis = units.MethanolSynthesis(ins=mixer-0)
    flash_pressure = 1.5e5 # Pa
    
    turbine = bst.IsentropicTurbine(
        ins=synthesis-0, P=flash_pressure, vle=False,
        eta=0.80, # Isentropic efficiency (assumed)
        efficiency=0.95, # Generator efficiency (assumed)
    )
    bst.Flash(ins=turbine-0, outs=[purge_gas, crude_methanol], V=0.27, P=flash_pressure)

@bst.SystemFactory(
    ID='syngas2methanol_sys',
    ins=[POME_kwargs, steam_kwargs],
    outs=[dict(ID='crude_methanol', price=methanol_price), dict(ID='purge_gas'), dict(ID='digestate')],
)
def create_system(ins, outs, EFB=True):
    """
    Create a system that converts POME (and optionally EFB) into crude
    methanol. A heat exchanger network recovers heat from the hot syngas to
    preheat the reformer and gasifier feeds.

    Parameters
    ----------
    EFB : bool, optional
        Whether to convert EFB to syngas for methanol synthesis. Defaults to True.

    Examples
    --------
    >>> import biosteam as bst
    >>> from biorefineries import syngas2methanol as s2m
    >>> bst.settings.set_thermo(s2m.create_thermo())
    >>> s2m.load_settings()
    >>> bst.F.set_flowsheet('syngas2methanol_example')
    >>> sys = s2m.create_system(operating_hours=s2m.operating_hours)
    >>> sys.simulate()
    >>> crude_methanol = sys.flowsheet.stream.crude_methanol
    >>> round(crude_methanol.imass['Methanol']) # kg/hr
    2142

    """
    POME, steam = ins
    crude_methanol, purge_gas, digestate = outs
    POME_sys = create_POME_to_syngas_system(
        ins=[POME, steam],
        outs=['POME_syngas', digestate, 'POME_condensate'],
        area=100,
    )
    if EFB:
        EFB_sys = create_EFB_to_syngas_system(
            outs=['EFB_syngas', 'biochar', 'EFB_condensate', 'flue_gas', 'ash'],
            area=200,
        )
        EFB_syngas = EFB_sys-0
    else:
        EFB_syngas = 'EFB_syngas'
    create_methanol_synthesis_system(
        ins=[POME_sys-0, EFB_syngas],
        outs=[crude_methanol, purge_gas],
        area=300,
    )
    bst.HeatExchangerNetwork()
