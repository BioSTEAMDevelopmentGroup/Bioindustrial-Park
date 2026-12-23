# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Process model of the conversion of palm oil mill sidestreams to crude methanol
for preliminary techno-economic analysis and life cycle assessment.

References
----------
.. [1] Poluzzi, A.; Guandalini, G.; Guffanti, S.; Elsido, C.; Moioli, S.;
   Huttenhuis, P.; Rexwinkel, G.; Martelli, E.; Groppi, G.; Romano, M. C.
   Flexible Power & Biomass-to-Methanol Plants With Different Gasification
   Technologies. Front. Energy Res. 2022, 9, 795673. Supplementary
   Tables B1 (percentage of delivered-equipment cost method for fluid
   processing plants, from Peters & Timmerhaus) and B2 (fixed operating costs).
.. [2] Turton, R.; Bailie, R. C.; Whiting, W. B.; Shaeiwitz, J. A.;
   Bhattacharyya, D. Analysis, Synthesis, and Design of Chemical Processes,
   4th ed.; Prentice Hall, 2012. Operating labor correlation (Eq. 8.3) and
   4.5 operators hired per operator needed in the plant at any time.

"""
import biosteam as bst
from biorefineries.tea import create_cellulosic_ethanol_tea
from .property_package import create_thermo
from .settings import (
    load_settings, operating_hours, electricity_price, EFB_price, EFB_moisture,
    SGD_to_USD, operator_salary, CO2_per_carbon,
)
from .systems import create_system, set_POME_composition, set_EFB_composition

__all__ = (
    'operators',
    'Biorefinery',
)

def operators(particulate_steps, nonparticulate_steps):
    """
    Return the number of operators hired given the number of processing
    steps with particulate solids (transport, distribution, size control,
    and removal) and without (compressors, towers, reactors, heaters, and
    heat exchangers) [2].
    """
    operators_per_shift = (
        6.29 + 31.7 * particulate_steps ** 2 + 0.23 * nonparticulate_steps
    ) ** 0.5
    return 4.5 * operators_per_shift


class Biorefinery(bst.ProcessModel):
    """
    Process model of the conversion of palm oil mill effluent (POME) and,
    optionally, empty fruit bunches (EFB) to crude methanol.

    Parameters
    ----------
    EFB : bool, optional
        Whether to convert EFB to syngas for methanol synthesis. Defaults to True.

    Examples
    --------
    >>> from biorefineries import syngas2methanol as s2m
    >>> biorefinery = s2m.Biorefinery(EFB=False)
    >>> round(biorefinery.TCI(), 1) # MMSGD
    13.0
    >>> round(biorefinery.MSP(), 3) # USD/L crude methanol
    0.487

    """
    class Scenario:
        EFB: bool = True, '# whether to convert EFB to syngas for methanol synthesis'

    @classmethod
    def as_scenario(cls, scenario):
        return cls.Scenario(EFB=scenario)

    def create_thermo(self):
        return create_thermo()

    def create_system(self):
        load_settings()
        return create_system(EFB=self.scenario.EFB, operating_hours=operating_hours)

    def create_model(self):
        scenario = self.scenario
        system = self.system
        self.digester = self.R101
        self.reformer = self.R102
        self.methanol_synthesis = self.R301
        tea = self.tea = create_cellulosic_ethanol_tea(system)
        tea.operating_days = operating_hours / 24
        tea.income_tax = 0.22 # Indonesia corporate income tax
        tea.duration = (2027, 2047) # 20 year lifetime [1]
        tea.IRR = 0.10 # Discount rate [1]
        # Percentage of delivered-equipment cost method for fluid processing
        # plants [1]. Unit installed costs include installation,
        # instrumentation and controls, piping, and electrical systems
        # (262% of delivered-equipment cost).
        # installed = 262
        # tea.warehouse = 18 / installed # Buildings
        # tea.site_development = (10 + 70) / installed # Yard improvements and service facilities
        tea.additional_piping = 0 # Included in unit installed costs
        # direct = 360 # Total direct cost
        tea.proratable_costs = 0
        tea.field_expenses = 0
        # tea.construction = 41 / direct # Construction expenses
        # tea.contingency = 0.10
        # tea.other_indirect_costs = (33 + 4 + 22) / direct # Engineering and supervision, legal expenses, and contractor's fee
        # FCI = 504 # Fixed capital investment
        # tea.WC_over_FCI = 0.05
        # Fixed operating costs [1]
        # tea.maintenance = (0.05 + 0.005) * FCI / installed # Maintenance and repairs (5% of FCI) and operating supplies (0.5% of FCI)
        # tea.property_insurance = 0.01 + 0.01 # Insurance and local taxes (1% of FCI each)
        # Operating labor [2]; non-particulate steps are the digester, the
        # biogas compressor, the biogas and steam preheaters, the reformer,
        # methanol synthesis (reactor, syngas compressor, and recycle
        # compressor), and the turbine. The EFB route adds the dryer, the
        # steam preheater, the gasifier, the tar reformer, the scrubber, and
        # the syngas compressor (non-particulate steps) and feedstock handling
        # and biochar and ash removal (particulate steps).
        if scenario.EFB:
            tea.labor_cost = operators(2, 15) * operator_salary
        else:
            tea.labor_cost = operators(0, 9) * operator_salary
        tea.labor_burden = 0.25 # Laboratory costs (25% of operating labor) [1]
        # The carbon in the feedstocks is credited as CO2 taken up. All carbon
        # leaving the plant is emitted as CO2 (the purge gas is flared),
        # except for the carbon in crude methanol and in biochar (used as
        # fertilizer, with all of its carbon captured).
        feeds = system.feeds
        emissions = [i for i in system.products if i.ID not in ('crude_methanol', 'biochar')]
        system.define_process_impact(
            'GWP', name='Credited biogenic carbon', basis='kg',
            inventory=lambda: CO2_per_carbon * sum([i.get_atomic_flow('C') for i in feeds]) * operating_hours, # kg CO2 / yr
            CF=-1.,
        )
        system.define_process_impact(
            'GWP', name='Direct emissions', basis='kg',
            inventory=lambda: CO2_per_carbon * sum([i.get_atomic_flow('C') for i in emissions]) * operating_hours, # kg CO2 / yr
            CF=1.,
        )
        model = bst.Model(system)
        parameter = model.parameter
        indicator = model.indicator

        def uniform(lb, baseline, ub, **kwargs):
            return parameter(**kwargs, distribution='uniform', baseline=baseline, bounds=(lb, ub))

        # Anaerobic digestion (CRecTech)
        @uniform(70000, 80000, 100000, units='mg/L', element='POME', coupled=True)
        def set_POME_COD(COD):
            set_POME_composition(self.POME, COD)

        @uniform(0.82, 0.85, 0.88, units='-', element=self.digester, coupled=True)
        def set_COD_removal(COD_removal):
            self.digester.COD_removal = COD_removal

        @uniform(0.80, 0.90, 0.90, units='-', element=self.digester, coupled=True)
        def set_methane_yield(methane_yield):
            self.digester.methane_yield = methane_yield

        # Electrified biogas reforming and methanol synthesis (Nava & Romano 2026)
        @uniform(0.95, 0.958, 0.973, units='-', element=self.reformer, coupled=True)
        def set_methane_conversion(methane_conversion):
            self.reformer.methane_conversion = methane_conversion

        @uniform(0.95, 0.99, 1.0, units='-', element=self.reformer, coupled=True)
        def set_reformer_heating_efficiency(heating_efficiency):
            self.reformer.heating_efficiency = heating_efficiency

        if scenario.EFB:
            self.dryer = self.U201
            self.gasifier = self.R201

            @uniform(0.55, EFB_moisture, 0.65, units='-', element='EFB', coupled=True)
            def set_EFB_moisture(moisture):
                set_EFB_composition(self.EFB, moisture)

            @uniform(0.5 * EFB_price, EFB_price, 2 * EFB_price, units='USD/kg', element='EFB')
            def set_EFB_price(price):
                self.EFB.price = price

            @uniform(0.50, 0.65, 0.80, units='-', element=self.dryer, coupled=True)
            def set_dryer_efficiency(efficiency):
                self.dryer.efficiency = efficiency

            @uniform(0.60, 0.70, 0.80, units='-', element=self.gasifier, coupled=True)
            def set_carbon_conversion(carbon_conversion):
                self.gasifier.carbon_conversion = carbon_conversion

            @uniform(0.2, 0.3, 0.5, units='-', element=self.gasifier, coupled=True)
            def set_excess_air(excess_air):
                self.gasifier.excess_air = excess_air

        # Economics
        @uniform(0.8 * electricity_price, electricity_price, 1.2 * electricity_price, units='USD/kWh', element='Electricity')
        def set_electricity_price(price):
            bst.settings.electricity_price = price

        @uniform(0.08, 0.10, 0.12, units='-', element='TEA')
        def set_IRR(IRR):
            tea.IRR = IRR

        @indicator(units='MMSGD')
        def TCI():
            return tea.TCI / SGD_to_USD / 1e6

        @indicator(units='USD/L')
        def MSP():
            crude_methanol = self.crude_methanol
            price = tea.solve_price(crude_methanol) # USD/kg crude methanol
            return price * crude_methanol.rho / 1000 # USD/L crude methanol

        @indicator(units='%')
        def IRR():
            return tea.solve_IRR()

        @indicator(units='kg*CO2e/kg')
        def GWP():
            return system.get_product_impact(self.crude_methanol, 'GWP') # kg CO2e / kg crude methanol

        return model
