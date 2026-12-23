# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Process settings and baseline assumptions for the conversion of palm oil
mill sidestreams to crude methanol.

Industrial data are from CRecTech's preliminary TEA of the POME to crude
methanol process ("Biogas to BioMethanol Calculation" workbook), in USD.
The total capital investment is reported in SGD.

References
----------
.. [1] European Commission. Environmental Footprint 2.0 reference package.
   Process steam from natural gas, production mix, at heat plant, 90%
   efficiency.
.. [2] Methanol Institute. Carbon Footprint of Methanol; 2022.
   https://www.methanol.org/wp-content/uploads/2022/01/CARBON-FOOTPRINT-OF-METHANOL-PAPER_1-31-22.pdf

"""
import biosteam as bst

__all__ = (
    'load_settings',
    'SGD_to_USD',
    'EUR_to_USD',
    'CEPCI_2023',
    'operating_hours',
    'POME_flow',
    'EFB_flow',
    'EFB_moisture',
    'steam_to_biogas',
    'electricity_price',
    'EFB_price',
    'methanol_price',
    'IDR_to_USD',
    'operator_salary',
    'CO2_per_carbon',
    'electricity_GWP',
    'heat_GWP',
    'steam_GWP',
    'natural_gas_GWP',
    'fossil_methanol_GWP',
)

# %% Currencies and cost indices

SGD_to_USD = 0.77 # USD / SGD; to report the total capital investment in SGD
EUR_to_USD = 1.0813 # USD / EUR; 2023 average (ECB)
IDR_to_USD = 1 / 16400 # USD / IDR; approximate 2025 average
CEPCI_2023 = 797.9

# %% Mill and plant capacity (CRecTech)

operating_hours = 8000 # hr / yr; biogas and methanol plants
FFB_processed = 60 * 5000 # MT / yr; 60 MT/hr mill operating 5000 hr/yr
POME_flow = 0.55 * FFB_processed * 1000 / operating_hours # kg / hr; 0.55 MT POME per MT FFB
EFB_flow = 0.17 * FFB_processed * 1000 / operating_hours # kg / hr; 0.17 MT EFB fibre per MT FFB
EFB_moisture = 0.55 # wt; EFB fibre moisture content
steam_to_biogas = 0.4821 # kg / Nm3; back pressure steam from mill (2.5 to 3 bar)

# %% Prices (CRecTech)

# CRecTech's operating cost for the electrified configuration is 430 USD/MT
# methanol, and 350 USD/MT methanol when biogas is burned for heating
# instead. Both configurations share all other costs, so the difference
# gives the implied electricity price. The remaining (non-electricity)
# operating costs are not itemized, so fixed operating costs (labor,
# maintenance, etc.) are estimated in the TEA instead.
CRecTech_biogas = 6.426e6 # Nm3 / yr
CRecTech_methanol = CRecTech_biogas / 1000 # MT / yr; 1 MT methanol per 1000 Nm3 biogas (electrified configuration)
CRecTech_electricity = (50 + 2500) * 8000 # kWh / yr; biogas plant + methanol plant (electrified)
CRecTech_biogas_burned = 2000 / 6 * 8000 # Nm3 / yr; 2000 kW heating with 6 kWh/Nm3 biogas
CRecTech_methanol_biogas_heating = (CRecTech_biogas - CRecTech_biogas_burned) / 1000 # MT / yr
CRecTech_electricity_biogas_heating = (50 + 600) * 8000 # kWh / yr
CRecTech_operating_cost = 430 * CRecTech_methanol # USD / yr
CRecTech_operating_cost_biogas_heating = 350 * CRecTech_methanol_biogas_heating # USD / yr
electricity_price = 0.061 # USD / kWh, Indonesia
EFB_price = 15 / 1000 # USD / kg
methanol_price = 900 / 1000 # USD / kg; ex mill
operator_salary = 60e6 * IDR_to_USD # USD / yr; average production operator salary in Indonesia (Payscale, 2025)

# %% Life cycle assessment

# Global warming potential (GWP) over 100 years. Biogenic carbon is credited:
# the carbon in POME and EFB is CO2 taken up from the atmosphere and the
# carbon leaving the plant is CO2 emitted, except for the carbon in crude
# methanol and in biochar (used as fertilizer, with all of its carbon
# captured). The purge gas is flared and the carbon in the digestate is
# released as CO2.
CO2_per_carbon = 44.0095 # kg CO2 / kmol carbon
electricity_GWP = 0. # kg CO2e / kWh; renewable electricity, so cooling utilities (pumping and refrigeration) have no impact either
heat_GWP = 0.0848 # kg CO2e / MJ; steam from natural gas [1]
steam_GWP = heat_GWP * (2725 - 105) / 1000 # kg CO2e / kg; saturated steam at 3 bar (2725 kJ/kg) from water at 25 C (105 kJ/kg)
natural_gas_GWP = 0.568 + CO2_per_carbon / 16.0425 # kg CO2e / kg; supply [2] and combustion
fossil_methanol_GWP = 0.367 + 0.400 # kg CO2e / kg; well-to-gate (natural gas supply and methanol production, without end-of-life emissions) [2]

# %% Settings

def load_settings():
    """
    Set the cost index, electricity price, heat transfer efficiencies
    of all heating and cooling agents to 1, and the GWP characterization
    factors of electricity and heating agents.

    Examples
    --------
    >>> import biosteam as bst
    >>> from biorefineries.syngas2methanol import load_settings
    >>> load_settings()
    >>> [i.heat_transfer_efficiency for i in bst.settings.heating_agents]
    [1, 1, 1, 1]

    """
    settings = bst.settings
    settings.CEPCI = CEPCI_2023
    settings.electricity_price = electricity_price
    for agent in (*settings.heating_agents, *settings.cooling_agents):
        agent.heat_transfer_efficiency = 1
    settings.define_impact_indicator('GWP', 'kg*CO2e')
    settings.set_electricity_CF('GWP', electricity_GWP)
    for ID in ('low_pressure_steam', 'medium_pressure_steam', 'high_pressure_steam'):
        settings.set_utility_agent_CF(ID, 'GWP', heat_GWP, basis='MJ')
    settings.set_utility_agent_CF('natural_gas', 'GWP', natural_gas_GWP, basis='kg')
