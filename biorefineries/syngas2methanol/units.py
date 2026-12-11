# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Unit operations for the conversion of palm oil mill sidestreams
(POME and EFB) to crude methanol.

Purchase costs are delivered-equipment costs and bare module factors
account for installation, instrumentation and controls, piping, and
electrical systems, following the percentage of delivered-equipment cost
method [5]: 2.62 for fluid processing and 1.89 for solid processing.
Buildings, yard improvements, service facilities, indirect costs,
contingencies, and working capital are in the TEA. Literature costs that
are fixed-capital investments (i.e., including indirect costs and
contingencies) are divided by the fixed-capital investment factor (5.04
for fluid processing) and literature costs that are total direct costs are
divided by the total direct cost factor (3.60 for fluid processing) to
give the delivered-equipment cost.

References
----------
.. [1] Nava, A.; Romano, M. C. Biogas and Power to Methanol via Electrified
   Steam Methane Reforming: A Techno-Economic Optimisation.
   Sustainable Energy Fuels 2026. Table 5 (eSMR-based plant processing
   3900 Nm3/hr biogas, kEUR 2023).
.. [2] MPOB. Biogas capture and utilisation from palm oil mill effluent:
   RM 4-6 million investment for a biogas trapping facility.
.. [3] Poluzzi, A.; Guandalini, G.; Guffanti, S.; Elsido, C.; Moioli, S.;
   Huttenhuis, P.; Rexwinkel, G.; Martelli, E.; Groppi, G.; Romano, M. C.
   Flexible Power & Biomass-to-Methanol Plants With Different Gasification
   Technologies. Front. Energy Res. 2022, 9, 795673. Supplementary Table B5
   (fixed-capital investment and Lang factors of the indirect gasification
   plant, MEUR 2019, 100 MW LHV of biomass at 45% moisture).
.. [4] Mujumdar, A. S.; Zhonghua, W. Thermal Drying Technologies: Cost-Effective
   Innovation Aided by Mathematical Modeling Approach. Drying Technol. 2008,
   26, 145-153. As cited by Hasna, A. M. Microwave Processing Applications
   in Chemical Engineering: Cost Analysis. J. Appl. Sci. 2011, 11, 3613-3618.
.. [5] Peters, M. S.; Timmerhaus, K. D.; West, R. E. Plant Design and
   Economics for Chemical Engineers, 5th ed.; McGraw-Hill, 2003. As reported
   by Poluzzi et al. [3], Supplementary Table B1.

"""
import biosteam as bst
import flexsolve as flx
from biosteam.units.decorators import cost
from biosteam.units.design_tools.heat_transfer import counter_current_heat_exchange
from .settings import EUR_to_USD, CEPCI_2023, POME_flow

__all__ = (
    'AnaerobicDigester',
    'ElectrifiedReformer',
    'MethanolSynthesis',
    'MicrowaveDryer',
    'EFBGasifier',
    'compression_power',
)

V_normal = 22.414 # Nm3 / kmol
# Percentage of delivered-equipment cost method [5]
F_installed_fluid = 1 + 0.47 + 0.36 + 0.68 + 0.11 # Installation, instrumentation and controls, piping, and electrical; fluid processing
F_installed_solid = 1 + 0.45 + 0.18 + 0.16 + 0.10 # Installation, instrumentation and controls, piping, and electrical; solid processing
F_direct_fluid = 3.60 # Total direct plant cost / delivered-equipment cost; fluid processing
F_FCI_fluid = 5.04 # Fixed-capital investment / delivered-equipment cost; fluid processing
F_FCI_solid = 3.97 # Fixed-capital investment / delivered-equipment cost; solid processing
CEPCI_2008 = 575.4
CEPCI_2019 = 607.5
biogas_flow_Nava = 3900 # Nm3 / hr [1]
methanol_flow_Nava = 0.701 * biogas_flow_Nava / V_normal * 32.04 # kg / hr; 70.1% carbon efficiency at base load [1]
dry_biomass_flow_Poluzzi = ( # kg / hr; from the annual biomass cost [3]
    13.32e6 / 45.72 # MT / yr; 13.32 MEUR / yr at 45.72 EUR / MT
    * (1 - 0.45) # dry basis
    / 7884 * 1000 # 7884 hr / yr
)

def compression_power(F_mol, T, P_in, P_out, N_stages, efficiency, k):
    """
    Return the electricity [kW] to compress an ideal gas in stages of equal
    pressure ratio with intercooling to the inlet temperature.

    Parameters
    ----------
    F_mol : float
        Molar flow rate [kmol/hr].
    T : float
        Inlet temperature [K].
    P_in : float
        Inlet pressure [Pa].
    P_out : float
        Outlet pressure [Pa].
    N_stages : int
        Number of stages.
    efficiency : float
        Overall efficiency (isentropic times mechanical-electric).
    k : float
        Heat capacity ratio.

    """
    if P_out <= P_in: return 0.
    R = 8.314 # J / mol / K
    ratio = (P_out / P_in) ** (1 / N_stages)
    work = N_stages * k / (k - 1) * R * T * (ratio ** ((k - 1) / k) - 1) / efficiency # J / mol
    return F_mol * work / 3600 # kW


# %% POME to biogas

@cost('POME flow rate', 'Anaerobic digester', units='kg/hr', S=POME_flow,
      cost=5e6 / 3.09 / F_FCI_fluid, CE=584.6, n=0.6, BM=F_installed_fluid, kW=50)
class AnaerobicDigester(bst.Unit):
    """
    Create an anaerobic digester that converts organics in palm oil mill
    effluent (POME) to biogas. The methane produced is
    COD_removal * methane_yield of the theoretical methane yield
    (0.35 Nm3 CH4 / kg COD), assuming that organics are converted to
    methane and carbon dioxide. Unconverted organics leave in the digestate.
    The fixed-capital investment is RM 5 million (MPOB estimate of RM 4-6
    million [2]) for biogas capture at a 60 MT/hr mill; the electricity demand is 50 kW
    (CRecTech). Estimates of RM 15-20 million for covered lagoons and tank
    digesters at the same scale include gas engines for power generation,
    which are not needed here.

    Parameters
    ----------
    ins :
        * [0] POME.
    outs :
        * [0] Biogas.
        * [1] Digestate.
    COD_removal : float, optional
        Fraction of chemical oxygen demand removed. Defaults to 0.85.
    methane_yield : float, optional
        Fraction of removed chemical oxygen demand converted to methane.
        Defaults to 0.90.
    T : float, optional
        Operating temperature [K]. Defaults to 308.15.

    """
    _N_ins = 1
    _N_outs = 2
    _units = {'POME flow rate': 'kg/hr'}
    ticket_name = 'R'

    def _init(self, COD_removal=0.85, methane_yield=0.90, T=308.15):
        self.COD_removal = COD_removal
        self.methane_yield = methane_yield
        self.T = T
        self.reactions = bst.ParallelReaction([
            bst.Reaction(f'{i} + H2O -> CH4 + CO2', reactant=i, X=1.,
                         correct_atomic_balance=True)
            for i in ('Glucan', 'Xylan', 'Lignin', 'PalmOlein')
        ])

    def _run(self):
        biogas, digestate = self.outs
        digestate.mix_from(self.ins)
        self.reactions.X[:] = self.COD_removal * self.methane_yield
        self.reactions(digestate)
        biogas.empty()
        biogas.imol['CH4', 'CO2'] = digestate.imol['CH4', 'CO2']
        digestate.imol['CH4', 'CO2'] = 0
        biogas.phase = 'g'
        digestate.phase = 'l'
        biogas.T = digestate.T = self.T
        biogas.P = digestate.P = 101325

    def _design(self):
        self.design_results['POME flow rate'] = self.ins[0].F_mass


# %% Biogas to syngas

@cost('Biogas flow rate', 'Auxiliaries', units='Nm3/hr', S=biogas_flow_Nava,
      cost=115e3 * EUR_to_USD / F_FCI_fluid, CE=CEPCI_2023, n=0.6, BM=F_installed_fluid)
class ElectrifiedReformer(bst.Unit):
    """
    Create an electrified (direct Joule-heated) reformer that converts
    compressed and preheated biogas and steam into syngas by bi-reforming
    (3CH4 + CO2 + 2H2O -> 4CO + 8H2) at 750-900 C. The electricity demand is
    the heating duty divided by the heating efficiency. The reformer and
    auxiliary costs are total installed costs (including indirect costs and
    contingencies) from Nava and Romano [1]; the biogas compressor,
    preheaters, and syngas cooler are separate units.

    Parameters
    ----------
    ins :
        * [0] Biogas.
        * [1] Steam.
    outs :
        * [0] Syngas.
    T : float, optional
        Outlet temperature [K]. Defaults to 1073.15.
    P : float, optional
        Outlet pressure [Pa]. Defaults to 7e5.
    methane_conversion : float, optional
        Defaults to 0.958.
    heating_efficiency : float, optional
        Fraction of electricity delivered as heat to the reformer.
        Defaults to 0.99.

    """
    _N_ins = 2
    _N_outs = 1
    _units = {'Biogas flow rate': 'Nm3/hr',
              'Wet feed flow rate': 'Nm3/hr',
              'Heating duty': 'kW'}
    _F_BM_default = {'eSMR': F_installed_fluid}
    ticket_name = 'R'

    def _init(self, T=1073.15, P=7e5, methane_conversion=0.958, heating_efficiency=0.99):
        self.T = T
        self.P = P
        self.methane_conversion = methane_conversion
        self.heating_efficiency = heating_efficiency
        self.reaction = bst.Reaction(
            '3CH4 + CO2 + 2H2O -> 4CO + 8H2', reactant='CH4', X=methane_conversion,
        )

    def _run(self):
        syngas, = self.outs
        syngas.mix_from(self.ins)
        syngas.phase = 'g'
        self.reaction.X = self.methane_conversion
        self.reaction(syngas)
        syngas.T = self.T
        syngas.P = self.P

    def _design(self):
        biogas, steam = self.ins
        syngas, = self.outs
        design_results = self.design_results
        design_results['Biogas flow rate'] = biogas.F_mol * V_normal
        design_results['Wet feed flow rate'] = (biogas.F_mol + steam.F_mol) * V_normal
        duty = syngas.Hnet - biogas.Hnet - steam.Hnet # kJ / hr
        design_results['Heating duty'] = heating_duty = duty / 3600 # kW
        self.add_power_utility(heating_duty / self.heating_efficiency)

    def _cost(self):
        self._decorated_cost()
        wet_feed_flow = self.design_results['Wet feed flow rate']
        self.baseline_purchase_costs['eSMR'] = (
            EUR_to_USD * (104 * wet_feed_flow + 7492) # [1]
            * bst.CE / CEPCI_2023 / F_FCI_fluid
        )


# %% Syngas to methanol

@cost('Methanol flow rate', 'Syngas compressor', units='kg/hr', S=methanol_flow_Nava,
      cost=3527e3 * EUR_to_USD / F_FCI_fluid, CE=CEPCI_2023, n=0.6, BM=F_installed_fluid)
@cost('Methanol flow rate', 'Recycle compressor', units='kg/hr', S=methanol_flow_Nava,
      cost=1052e3 * EUR_to_USD / F_FCI_fluid, CE=CEPCI_2023, n=0.6, BM=F_installed_fluid)
@cost('Methanol flow rate', 'Heat exchangers', units='kg/hr', S=methanol_flow_Nava,
      cost=1430e3 * EUR_to_USD / F_FCI_fluid, CE=CEPCI_2023, n=0.6, BM=F_installed_fluid)
@cost('Methanol flow rate', 'Reactor', units='kg/hr', S=methanol_flow_Nava,
      cost=6944e3 * EUR_to_USD / F_FCI_fluid, CE=CEPCI_2023, n=0.6, BM=F_installed_fluid)
@cost('Methanol flow rate', 'Boiler', units='kg/hr', S=methanol_flow_Nava,
      cost=1818e3 * EUR_to_USD / F_FCI_fluid, CE=CEPCI_2023, n=0.6, BM=F_installed_fluid)
@cost('Methanol flow rate', 'Auxiliaries', units='kg/hr', S=methanol_flow_Nava,
      cost=204e3 * EUR_to_USD / F_FCI_fluid, CE=CEPCI_2023, n=0.6, BM=F_installed_fluid)
class MethanolSynthesis(bst.Unit):
    """
    Create a methanol synthesis loop (compressor, recycle, and reactor) that
    converts syngas to methanol (CO + 2H2 -> CH3OH and CO2 + 3H2 -> CH3OH + H2O).
    All hydrogen and CO are converted (hydrogen reacts with CO first);
    CO2 converts with the hydrogen left and the rest remains. The
    electricity demand includes the syngas compressor and the recycle
    compressor. Costs (total installed costs, including indirect costs and
    contingencies) and design assumptions are from Nava and Romano [1].

    Parameters
    ----------
    ins :
        * [0] Syngas.
    outs :
        * [0] Effluent.
    T : float, optional
        Outlet temperature [K]. Defaults to 513.15.
    P : float, optional
        Operating pressure [Pa]. Defaults to 93e5.
    hydrogen_conversion : float, optional
        Overall conversion of hydrogen in the loop. Defaults to 1.
    compressor_efficiency : float, optional
        Isentropic times mechanical-electric efficiency. Defaults to 0.644.
    recycle_compressor_electricity : float, optional
        Electricity of the recycle compressor [kWh/kg methanol].
        Defaults to 0.043.

    """
    _N_ins = 1
    _N_outs = 1
    _units = {'Methanol flow rate': 'kg/hr'}
    ticket_name = 'R'

    def _init(self, T=513.15, P=93e5, hydrogen_conversion=1,
              compressor_efficiency=0.644, recycle_compressor_electricity=0.043):
        self.T = T
        self.P = P
        self.hydrogen_conversion = hydrogen_conversion
        self.compressor_efficiency = compressor_efficiency
        self.recycle_compressor_electricity = recycle_compressor_electricity

    def _run(self):
        feed, = self.ins
        effluent, = self.outs
        effluent.copy_like(feed)
        effluent.phase = 'g'
        hydrogen = self.hydrogen_conversion * feed.imol['H2']
        CO_converted = min(feed.imol['CO'], hydrogen / 2)
        CO2_converted = min(feed.imol['CO2'], (hydrogen - 2 * CO_converted) / 3)
        effluent.imol['CO'] -= CO_converted
        effluent.imol['CO2'] -= CO2_converted
        effluent.imol['H2'] -= 2 * CO_converted + 3 * CO2_converted
        effluent.imol['Methanol'] += CO_converted + CO2_converted
        effluent.imol['H2O'] += CO2_converted
        effluent.T = self.T
        effluent.P = self.P

    def _design(self):
        feed, = self.ins
        effluent, = self.outs
        methanol = effluent.imass['Methanol'] - feed.imass['Methanol']
        self.design_results['Methanol flow rate'] = methanol
        compressor = compression_power(
            feed.F_mol, feed.T, feed.P, self.P, N_stages=3,
            efficiency=self.compressor_efficiency, k=1.4,
        )
        recycle_compressor = self.recycle_compressor_electricity * methanol
        self.add_power_utility(compressor + recycle_compressor)
        # Heat of reaction is removed by boiling water
        duty = (effluent.H + effluent.Hf) - (feed.H + feed.Hf) - 3600 * compressor
        self.add_heat_utility(duty, self.T)


# %% EFB to syngas

@cost('Microwave power', 'Microwave dryer', units='kW', S=1000,
      cost=1500e3, CE=CEPCI_2008, n=1, BM=F_installed_solid)
class MicrowaveDryer(bst.Unit):
    """
    Create a microwave dryer for wet biomass. The electricity demand is the
    heating duty divided by the microwave efficiency (about 65% for
    magnetrons [4]). The purchase cost is 1,500 USD (2008) per kW of microwave
    power, the low end of 1,500-5,500 USD/kW for complete systems
    (generator, cavity, and conveyor) [4], as large systems cost less per kW.
    Magnetrons are modular, so the cost scales linearly with power.

    Parameters
    ----------
    ins :
        * [0] Wet biomass.
    outs :
        * [0] Dried biomass.
        * [1] Vapor.
    moisture : float, optional
        Moisture content of dried biomass. Defaults to 0.10.
    T : float, optional
        Outlet temperature [K]. Defaults to 378.15.
    efficiency : float, optional
        Fraction of electricity absorbed as heat by the biomass.
        Defaults to 0.65.

    """
    _N_ins = 1
    _N_outs = 2
    _units = {'Microwave power': 'kW'}
    ticket_name = 'U'

    def _init(self, moisture=0.10, T=378.15, efficiency=0.65):
        self.moisture = moisture
        self.T = T
        self.efficiency = efficiency

    def _run(self):
        feed, = self.ins
        dried, vapor = self.outs
        dried.copy_like(feed)
        dry_mass = feed.F_mass - feed.imass['Water']
        water = dry_mass * self.moisture / (1 - self.moisture)
        vapor.empty()
        vapor.imass['Water'] = max(feed.imass['Water'] - water, 0)
        dried.imass['Water'] = feed.imass['Water'] - vapor.imass['Water']
        vapor.phase = 'g'
        dried.phase = 'l'
        dried.T = vapor.T = self.T
        dried.P = vapor.P = feed.P

    def _design(self):
        self.design_results['Microwave power'] = power = (self.H_out - self.H_in) / 3600 # kW
        self.add_power_utility(power / self.efficiency)


# Fixed-capital investment / Lang factor [3]; costs marked * are direct costs
# (including installation and balance of plant) [3], converted to
# delivered-equipment costs with the total direct cost factor
@cost('Dry feed flow rate', 'Feedstock handling*', units='kg/hr', S=dry_biomass_flow_Poluzzi,
      cost=8.91e6 / 1.48 / F_direct_fluid * EUR_to_USD, CE=CEPCI_2019, n=0.31, BM=F_installed_fluid)
@cost('Dry feed flow rate', 'Steam CFB gasifier*', units='kg/hr', S=dry_biomass_flow_Poluzzi,
      cost=13.27e6 / 1.42 / F_direct_fluid * EUR_to_USD, CE=CEPCI_2019, n=0.75, BM=F_installed_fluid)
@cost('Dry feed flow rate', 'Ceramic hot gas filter*', units='kg/hr', S=dry_biomass_flow_Poluzzi,
      cost=6.18e6 / 1.48 / F_direct_fluid * EUR_to_USD, CE=CEPCI_2019, n=0.67, BM=F_installed_fluid)
@cost('Dry feed flow rate', 'Catalytic tar reformer*', units='kg/hr', S=dry_biomass_flow_Poluzzi,
      cost=15.26e6 / 1.42 / F_direct_fluid * EUR_to_USD, CE=CEPCI_2019, n=0.67, BM=F_installed_fluid)
@cost('Dry feed flow rate', 'Scrubber', units='kg/hr', S=dry_biomass_flow_Poluzzi,
      cost=1.23e6 / F_FCI_fluid * EUR_to_USD, CE=CEPCI_2019, n=0.67, BM=F_installed_fluid)
@cost('Dry feed flow rate', 'Liquid redox desulfurization', units='kg/hr', S=dry_biomass_flow_Poluzzi,
      cost=2.58e6 / F_FCI_fluid * EUR_to_USD, CE=CEPCI_2019, n=0.67, BM=F_installed_fluid)
@cost('Dry feed flow rate', 'Activated carbon', units='kg/hr', S=dry_biomass_flow_Poluzzi,
      cost=0.33e6 / F_FCI_solid * EUR_to_USD, CE=CEPCI_2019, n=0.67, BM=F_installed_solid)
@cost('Dry feed flow rate', 'Waste water treatment', units='kg/hr', S=dry_biomass_flow_Poluzzi,
      cost=1.66e6 / F_FCI_fluid * EUR_to_USD, CE=CEPCI_2019, n=0.67, BM=F_installed_fluid)
class EFBGasifier(bst.Unit):
    """
    Create an indirectly heated gasifier that converts biomass and steam
    into syngas and biochar. Part of the biomass is burned with
    excess air in a furnace to supply the heat of gasification; the fraction
    burned is solved so that the heat released equals the duty of the
    gasifier. As in BioSTEAM's fuel heating agents (`HeatUtility`), the flue
    gas leaves the furnace at the gasifier temperature plus the minimum
    approach temperature (`HeatUtility.dT`) and then preheats the air and
    the biomass burned in counter current heat exchangers. The heat released
    is the enthalpy of the preheated biomass and air less that of the flue
    gas and ash leaving the furnace.
    The rest is gasified: organics react with steam to CO and H2, and the
    water-gas shift reaction (CO + H2O -> CO2 + H2) adjusts the H2 to CO
    ratio as far as steam allows. Unconverted organics and ash
    leave as biochar. Costs are from the indirect (steam) gasification
    plant of Poluzzi et al. [3] for 20.3 MT/hr of dry biomass, scaled by
    the dry feed with the scaling exponent of each unit: feedstock handling,
    steam CFB gasifier, ceramic hot gas filter, catalytic tar reformer,
    scrubber, liquid redox desulfurization, activated carbon, and waste
    water treatment. The
    combustor (furnace), oxygen storage, belt dryer, CO2 removal, and
    syngas compressors are excluded.

    Parameters
    ----------
    ins :
        * [0] Dried biomass.
        * [1] Steam.
        * [2] Air.
    outs :
        * [0] Syngas.
        * [1] Biochar.
        * [2] Flue gas.
        * [3] Ash.
    T : float, optional
        Operating temperature [K]. Defaults to 1123.15.
    carbon_conversion : float, optional
        Fraction of organics converted to syngas. Defaults to 0.70.
    H2_to_CO : float, optional
        Target H2 to CO molar ratio. Defaults to 2.
    excess_air : float, optional
        Excess air of the furnace. Defaults to 0.3.
    dT : float, optional
        Minimum approach temperature of the air and biomass preheaters [K].
        Defaults to 5.

    """
    _N_ins = 3
    _N_outs = 4
    _units = {'Dry feed flow rate': 'kg/hr', 'Heating duty': 'kW', 'Biomass burned': 'kg/hr'}
    ticket_name = 'R'
    organics = ('Glucan', 'Xylan', 'Lignin', 'PalmOlein')

    def _init(self, T=1123.15, carbon_conversion=0.70, H2_to_CO=2,
              excess_air=0.3, dT=5):
        self.T = T
        self.carbon_conversion = carbon_conversion
        self.H2_to_CO = H2_to_CO
        self.excess_air = excess_air
        self.dT = dT
        self.fuel_fraction = 0.3 # Fraction of biomass burned (initial guess)
        self.reactions = bst.ParallelReaction([
            bst.Reaction(f'{i} + H2O -> CO + H2', reactant=i, X=1.,
                         correct_atomic_balance=True)
            for i in self.organics
        ])
        self.combustion = self.chemicals.get_combustion_reactions()

    def _gasify(self, gasified_fraction):
        """Gasify a fraction of the biomass and return the duty [kJ/hr]."""
        biomass, steam, air = self.ins
        syngas, biochar, flue_gas, ash = self.outs
        syngas.phase = 'g'
        syngas.copy_flow(biomass)
        syngas.mol *= gasified_fraction
        syngas.mol += steam.mol
        self.reactions.X[:] = self.carbon_conversion
        self.reactions(syngas)
        ratio = self.H2_to_CO
        CO, H2, H2O = syngas.imol['CO', 'H2', 'H2O']
        shift = min(max((ratio * CO - H2) / (1 + ratio), 0), 0.99 * H2O)
        syngas.imol['CO', 'H2', 'H2O', 'CO2'] += [-shift, shift, -shift, shift]
        solids = (*self.organics, 'Ash')
        biochar.empty()
        biochar.imol[solids] = syngas.imol[solids]
        syngas.imol[solids] = 0
        biochar.phase = 's'
        syngas.T = biochar.T = self.T
        syngas.P = biochar.P = 101325
        return syngas.Hnet + biochar.Hnet - gasified_fraction * biomass.Hnet - steam.Hnet

    def _run(self):
        biomass, steam, air = self.ins
        syngas, biochar, flue_gas, ash = self.outs
        # Heat released by burning all the biomass
        flue_gas.phase = 'g'
        flue_gas.copy_flow(biomass)
        ash.empty()
        ash.phase = 's'
        ash.imol['Ash'] = flue_gas.imol['Ash']
        flue_gas.imol['Ash'] = 0
        self.combustion.force_reaction(flue_gas)
        O2 = -flue_gas.imol['O2'] * (1 + self.excess_air)
        air.empty()
        air.phase = 'g'
        air.imol['O2', 'N2'] = [O2, O2 * 0.79 / 0.21]
        flue_gas.mol += air.mol
        flue_gas.T = ash.T = self.T + bst.HeatUtility.dT
        flue_gas.P = ash.P = 101325
        # Preheat the air and then the biomass burned with the flue gas
        preheated_air = air.copy()
        flue_gas_after_air = flue_gas.copy()
        counter_current_heat_exchange(
            flue_gas, air, flue_gas_after_air, preheated_air, dT=self.dT,
        )
        preheated_biomass = biomass.copy()
        flue_gas_after_biomass = flue_gas_after_air.copy()
        counter_current_heat_exchange(
            biomass, flue_gas_after_air, preheated_biomass, flue_gas_after_biomass, dT=self.dT,
        )
        heat_released = preheated_biomass.Hnet + preheated_air.Hnet - flue_gas.Hnet - ash.Hnet
        flue_gas.copy_like(flue_gas_after_biomass)
        # Burn just enough biomass to supply the heat of gasification
        self.fuel_fraction = fuel_fraction = flx.IQ_interpolation(
            lambda fuel_fraction: fuel_fraction * heat_released - self._gasify(1 - fuel_fraction),
            0, 1, x=self.fuel_fraction, xtol=1e-9, ytol=1,
        )
        self.duty = self._gasify(1 - fuel_fraction)
        flue_gas.F_mol *= fuel_fraction
        air.F_mol *= fuel_fraction
        ash.F_mol *= fuel_fraction

    def _design(self):
        design_results = self.design_results
        feed = self.ins[0]
        design_results['Dry feed flow rate'] = feed.F_mass - feed.imass['Water']
        design_results['Heating duty'] = self.duty / 3600 # kW
        design_results['Biomass burned'] = self.fuel_fraction * feed.F_mass
