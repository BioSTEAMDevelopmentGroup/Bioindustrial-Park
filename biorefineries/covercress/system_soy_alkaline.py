#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec  3 11:45:26 2026

@author: princyk2
"""

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov  4 15:59:08 2026

@author: princyk2
"""




# protein extraction with enzyme

#TODO after drying might need heat exchanger when cools to 70 ° C
#TODO find out the how water split during extraction
import biosteam as bst
from biosteam import preferences
import numpy as np
from biorefineries.cellulosic import create_facilities
from biosteam import SystemFactory
from biosteam import System
from biorefineries.covercress import units_oil 
from biorefineries.covercress.chemicals_cc import create_covercress_chemicals
from biorefineries.covercress.process_settings import price, CFs, chem_index, _GDP_2007_to_2010,_lps
from biosteam.units import LLEUnit
from thermosteam import indexer, equilibrium, settings
from biorefineries.corn.units import SlurryMixTank
__all__=('create_covercress_oil_sys',)
bst.preferences.update(flow = 'kg/hr',composition = True)
chemicals = create_covercress_chemicals()
bst.settings.set_thermo(chemicals)
# T_PREHEAT_K = 35.0 + 273.15 #-refer[4]
# T_DRYER_FLAKES_K = 85.0 + 273.15  #-refer[4] design target; align with DrumDryer API
debris_frac = 0.015 #-refer[4]
# hexane_mass_ratio = 1.0 #refer ref excel
# Extraction specs
solvent_ID = 'Hexane'
# System settings
# System.converge_method = 'wegstein'
# System.default_maxiter = 100
# System.default_molar_tolerance = 0.01
# System.default_relative_molar_tolerance = 0.0001 # supersedes absolute tolerance
# System.strict_convergence = True 
# Mass fraction of *lipids* in miscella (miscella = lipids + solvent in this model).
# 0.25 => 25 % "oil" in miscella, 75 % hexane by mass.
# miscella_lipid_mass_frac = 0.25
# Cake-side extraction parameter (SolventExtraction.residual_oil_mass_fraction).
# residual_oil_in_cake = 0.01
# Wet-cake hexane holdup (SolventExtraction.solvent_mass_fraction_in_cake); set None to disable.
# solvent_mass_frac_in_cake = 0.30
#TODO temp set is 300 ° k for inlet covercress but later update from 110 C to 300 K by setting heat utility
total_feed = 2548     # kg/hr total at gate assumed pennycress refer[4]

feed = bst.Stream(
    'flake_feed',
    soybean=total_feed * (1 - debris_frac),   # 98,500 kg/hr
    Debris=total_feed * debris_frac,
    units='kg/hr',
    T=300.0,
    P=101325.0,
)
solids_retentate={'Glucose','Protein','Ash','Lignin','Sucrose','Cellulose','Hemicellulose'}
lipids = (
     'Lipid', 'Oil',
     'PL', 'Phospholipid',
     'FFA', 'OleicAcid',
     'MAG', 'MonoOlein', 'DAG', 'DiOlein', 'TAG', 'TriOlein','Tristearin',
     'LinoleicAcid', 'LinolenicAcid','Stericacid','OOO', 'LLL', 'LnLnLn', 'SSS','NHP','Palmiticacid','PPP'
 )

def screw_press_permeate(chemicals):
    # Build a split dictionary which return the rententate split fraction
    lipid_permeate = 0.7
    water_permeate = 0.2 #TODO later can be changed the fraction of water goes into the oil
    
   
    s={}
    # print("dictionary of all chemicl")
    for k in solids_retentate:
        if k in chemicals:
            s[k]=0.0   
    for ID in lipids:
        if ID in chemicals:
            s[ID] = lipid_permeate
        if 'Water' in chemicals:
            s['Water'] = water_permeate
        elif 'H2O' in chemicals:
            s['H2O'] = water_permeate
    
    return s
@SystemFactory(
    ID='oil_extraction_sys',
    ins=['raw_seed'],
    outs=[
        dict(ID='SAF', units='kg/hr', price=price['SAF']),
        dict(ID='protein_isolate', units='kg/hr', price=price['protein_isolate']),
        #  coproducts:
        dict(ID='naphtha_product', units='kg/hr', price=price['Naptha']),
        dict(ID='green_diesel', units='kg/hr', price=price['Green_diesel']),
        dict(ID='propane', units='kg/hr', price=price['Propane']),
    ],
)
# @SystemFactory(ID='oil_extraction_sys', ins=['raw_seed'], 
#                outs=[dict(ID='SAF', units='kg/hr', price=price['SAF']),
#                dict(ID='protein_powder', units='kg/hr', price=price['protein_isolate']),
#                ],
#                      )
        
 
# @SystemFactory(ID='oil_extraction_sys', ins=['raw_seed'], )
def create_covercress_oil_sys(ins,outs,moisture_content=0.03):# maxmium oil recovery obtained when the cooked seeds was at 3 %
    raw_seed, = ins
    # protein_isolate=outs
    SAF, protein_isolate, naphtha_product, green_diesel, propane = outs
    chemicals=feed.chemicals
    split=screw_press_permeate(chemicals)
    
    C101 = units_oil.ConveyingBelt('C101', ins=raw_seed, outs='to_screen')
    U102 = units_oil.VibratingScreen(
        'U102', ins=C101-0, outs=('screened_seed', 'overs'),
        split= 1,  # set per screening assumption assumed here =1
    )
    U103 = units_oil.SeedCleaningSystem(
        'U103',
        ins=U102-0,
        outs=('clean_seed', 'cleaning_reject'),
        split={'soybean':1.0,'Debris': 0.0},  # refre[4]
    )
    T00=units_oil.SeedStorage('T00', ins=U103-0,outs='seed_for_processing')
    U104 = units_oil.Cooking(
        'U104',
        ins=(T00-0, 'conditioner_air', 'conditioner_natural_gas'),
        outs=('conditioned_seed', 'conditioner_outlet_air', 'conditioner_emissions'),
        moisture_content=0.09,
        split=0.0,
        T=273+35,
        utility_agent='Steam',
    )#refer 4
    #refer [6] and refer [2] in the canola processing then operation wired from conditioninf->flaking>cooking, 
    # conditionng -->soften the outer shell and moisture levels for optimal preparation performance.in refer[2] the MC durinf storage is 9 % so I assumed once after seed cleaning we adjust the moisture to 9 % and then after cooking final MC reduced to 3-4 % refer[2]
    U105=units_oil.SeedFlaking("U105", ins=U104-0, outs= "seed_flakes", )
  
    U106= units_oil.SeedConditioning(
        'U106',
        ins=(U105-0, 'dryer_air', 'dryer_natural_gas'),
        outs=('flakes_dried', 'dryer_outlet_air', 'dryer_emissions'),
        moisture_content=0.03,
        split=0.0,
        T=273+85,
        utility_agent='Steam',
    ) #refer4
    #TODO check later where to direct emsiions from dryer 
    U107 =bst.ScrewPress('U107', U106-0,outs=('pressed_oil','press_cake'),  #for cost refer[seider pg No482]
                         split=split)
    H101 = bst.HXutility(
        'H101',
        ins=U107-1,
        outs='press_cake_cooled',
        T=60+273,
        
    )
    C102 = units_oil.ConveyingBelt(
        'C102',
        ins=H101-0,
        outs='cake_to_extraction',
    )
    
  
    fresh_solvent =bst.Stream('Hexane', phase='l',units='kg/hr',  price=price['Hexane'])
 
    T101 = units_oil.HexaneStorageTank('T101', ins=fresh_solvent, outs='hexane_from_storage')
  
    M102 = bst.Mixer('M102', ins=(T101-0,'solvent_recycle'), outs='U201_feed')

    # @M102.add_specification(run=False)   # not run=True
    # def adjust_solvent():
    #     fresh_out, solvent_recycle = M102.ins
    #     required_solvent = C102.outs[0].F_mass*1.0
    #     # if required_solvent <= 0:
    #     #     required_solvent = raw_seed.F_mass * hexane_mass_ratio
    
    #     recycled = solvent_recycle.imass['Hexane']
    #     if recycled > required_solvent:
    #         solvent_recycle.imass['Hexane'] = required_solvent
    #         # recycled = required_solvent
    #     makeup = max(0.0, required_solvent - recycled)
        
    #     T101.ins[0].empty()
    #     T101.ins[0].imass['Hexane'] = makeup  # Hexane_1
    #     T101._run()                            # then tank outlet
    #     M102._run()                            # mix once — NOT M102.run()
    hexane_mass_ratio = 0.9   # module-level, like S401.mol_solvent_per_mol_carrier

    @M102.add_specification(run=False)
    def adjust_solvent():
        req = hexane_mass_ratio * C102.outs[0].F_mass
        recycle = M102.ins[1]
        recycled = float(recycle.imass['Hexane'])
        # if recycled > req:
        #     recycle.imass['Hexane'] = req
        #     recycled = req
        # all recycled hexane is used (never deleted); makeup only covers the shortfall. If recycle > req
        # (transient during convergence) makeup is 0 and the solvent ratio is briefly above hexane_mass_ratio
        makeup = T101.ins[0]
        makeup.imass['Hexane'] = max(0.0, req - recycled)
        T101._run()
        M102._run()


    H102 = bst.HXutility(
           'H102',
           ins=M102-0,
           outs='U201_hot_feed',
           T=60+273,
       )
    # =============================================================================
    #OIL extraction from cake  why not sle ; sle assumes one solids vs liquid solvent and here we have mixture of solids two liquid strean and sle no countercurrent stgaes, we need multi stage
    # =============================================================================
#     U201 = bst.MultiStageMixerSettlers(
#         'U201',
#         N_stages=4,   #Refer [25]for Hexane  assumes overall efficiency is 50 %     the refernce 25 used ethanola as the solvent so they attained 99% recovery of oil with 5 stages                # real extractors ~6-8 ideal stages when stage =1, maximum Hexane in miscelle is 7 %
#         ins=[C102-0, H102-0], #also refer [47], minimm number of stages is 4 for solvent <=1:1
#         # feed_stages=[0, -1],              # solids in top, fresh solvent bottom (countercurrent) 
#         outs=['miscella', 'spent_cake'],
#         # phases=('s', 'l'),
#         top_chemical='Hexane', # top chemical is extraction solvent
#         partition_data={
#             'IDs': ('OOO', 'LLL', 'LnLnLn', 'SSS','Water','NHP',),
#             # 'K': np.array([5,5,5,5,0.003,5]),
            
#            'K': np.array([66.87,65.8,67.62,39.28,0.003,36.47]),  #why hexane not included :oils/water/NHP are what you characterize with partition K; hexane is the carrier. but it should be in the miscelle
# #             'IDs': ['Cellulose', 'Hemicellulose', 'Lignin', 'Ash', 'Protein', 'Glucose', 'Sucrose','water'],
# # 'K': np.array([0.00001,0.00001,0.0001,0.0001,  0.0001,     0.0001,      0.0001,0.99]),# this K for water matches the 0.002 % of water in miscelle refer in excel ref and refer[45]
#             'extract_chemicals': ['Hexane','OOO','LLL','LnLnLn','SSS','Water','NHP'],       # Hexane must be listed (in IDs or extract/raffinate) or MultiStageMixerSettlers drops it; U201_hexane_in_cake then returns 30 wt% to the cake. solvent reports to miscella #commenting because we ar enot forcing hexane into extract let biosteam do lle for liquid but forcfully keep solids in raffinate
#             'raffinate_chemicals': ['Cellulose','Hemicellulose','Lignin',
#                                     'Ash','Protein','Glucose','Sucrose'],
#         },
#     ) #why K=0 breaks becuase when K=0 the lle uses Exact K = 0 is numerically bad in the phase-fraction (Rashford–Rice) solve refer binary_phase fraction line59-89. ThermoSTEAM even does this in LLE: so in RR eq when k=0 activity for solids =1 whihc makes root fail refer excel ref
#     #water partiton coefficnet set in such a way that most water goes to cake and according to refe [45] water should be negiligle <0.02
    
#   #without partiton coefficent data UNIFAC styke for rigiurs LLE cal fails because if we didnt force solids like protein, cellulose into raffinate (unifac style not suited for solids) euilibrium crsahses, because our feed is mixture of solids an dliquids not liqui liquid so we must use partition coefficent

# #removed hexane partition coeff and let th ebiosteam calc the partiton 
    


#     # Solvent-laden meal leaving the extractor holds 26-30 wt% solvent (Demarco & Gibon 2020, OCL 27:60, section 6.2);
#     # partition_data sends all hexane to the miscella, so hexane is moved back to the cake after U201 solves
#     # N_stages is a design decision (fixed); one common lipid partition coefficient K is solved so the
# # extractor reaches the oil recovery. Triglycerides are fully miscible in hexane, so the same K is used for all lipids.
#     # Oil recovery 93-97 % ~ 0.5-1 wt% residual oil in meal (Kemper et al. 2014, US 8,668,879 B2; Demarco & Gibon 2020)
    
#     cake_hexane_mass_frac = 0.30
#     @U201.add_specification(run=False)
#     def U201_hexane_in_cake():
#         U201._run()
#         miscella, cake = U201.outs
#         # set both outlets from the hexane balance (U201._run() does not reset hexane on the cake outlet)
#         hex_in = sum(i.imass['Hexane'] for i in U201.ins)
#         hex_cake = cake_hexane_mass_frac / (1 - cake_hexane_mass_frac) * (cake.F_mass - cake.imass['Hexane'])
#         hex_cake = min(hex_cake, hex_in)
#         cake.imass['Hexane'] = hex_cake
#         miscella.imass['Hexane'] = hex_in - hex_cake
     # =============================================================================
# OIL extraction from cake
# MultiStageMixerSettlers (not SLE): solids + liquids, countercurrent stages.
# Partition data required: UNIFAC LLE is for liquid-liquid, not solids in feed.
# K=0 is numerically bad in Rashford-Rice; put solids in raffinate_chemicals.
# =============================================================================
    U201 = units_oil.SolventExtractor(
        'U201',
        N_stages=4,  # ref [47]: min ~4 stages for solvent <= 1:1; ~50% stage efficiency
        ins=[C102-0, H102-0],
        # feed_stages=[0, -1],  # cake top, solvent bottom (default countercurrent)
        outs=['miscella', 'spent_cake'],
        top_chemical='Hexane',
        partition_data={
            # Oils/water/NHP have finite K; Hexane is carrier (not in IDs).
            'IDs': ('OOO', 'LLL', 'LnLnLn', 'SSS', 'Water', 'PPP','NHP'),
            # Placeholders; lipid K overwritten by oil-recovery solve. Water K stays.
            'K': np.array([50., 50., 50., 50., 0.003,50, 50.]),
            # Only Hexane forced to extract. Oils/Water/NHP must NOT be here or
            # recovery is always ~100% and the K solve is meaningless.
            'extract_chemicals': ['Hexane'],
            'raffinate_chemicals': [
                'Cellulose', 'Hemicellulose', 'Lignin',
                'Ash', 'Protein', 'Glucose', 'Sucrose',
            ],
        },
    )
    # Water K ~0.003 -> miscella water << 0.02 wt% (ref [45]).
    # Oil recovery 93-97% ~ 0.5-1 wt% residual oil in meal
    # (Kemper et al. 2014; Demarco & Gibon 2020). N_stages fixed; solve one lipid K.
    U201.oil_recovery = 0.95  # UA parameter (try 0.93-0.97)
    lipid_index = [0, 1, 2, 3, 5,6]  # OOO, LLL, LnLnLn, SSS, NHP (skip Water)
    oil_IDs = ('OOO', 'LLL', 'LnLnLn', 'SSS','PPP')
    # Spent meal holds 26-30 wt% solvent (Demarco & Gibon 2020, OCL 27:60 §6.2).
    # extract_chemicals sends all Hexane to miscella; move 30 wt% back to cake after.
    cake_hexane_mass_frac = 0.30
    
    @U201.add_bounded_numerical_specification(x0=0.1, x1=200., xtol=1e-4, ytol=1e-5,checkbounds=False)
    def U201_oil_recovery(K):
        U201.partition_data['K'][lipid_index] = K #follows like how we tune V for evaporator to get final outlet target conc
        U201._run()
        oil_in = sum(i.imass[oil_IDs].sum() for i in U201.ins)
        if oil_in <= 0:
            return 0.
        return U201.outs[0].imass[oil_IDs].sum() / oil_in - U201.oil_recovery
    
    @U201.add_specification(run=False)
    def U201_hexane_in_cake():
        miscella, cake = U201.outs
        hex_in = sum(i.imass['Hexane'] for i in U201.ins)
        hex_cake = (
            cake_hexane_mass_frac / (1 - cake_hexane_mass_frac)
            * (cake.F_mass - cake.imass['Hexane'])
        )
        hex_cake = min(hex_cake, hex_in)
        cake.imass['Hexane'] = hex_cake
        miscella.imass['Hexane'] = hex_in - hex_cake
#splitter is used to include the loss of hexane during extraction
    S100 = bst.Splitter('S100', ins=U201-0, outs=('hexane_loss_m','miscella_to_recovery'), split={'Hexane': 0.0})
    S101 = bst.Splitter('S101', ins=U201-1, outs=('hexane_loss_c','cake_to_DT'), split={'Hexane': 0.0})
    M100 = bst.Mixer('M100', ins=(S100-0, S101-0), outs='hexane_loss_total')
    alpha = 0.5 # assuming the split is 50 % into miscelle and cake
    Hex = chemicals.index('Hexane')
    S101.loss=0.50 #0.2–0.6 kg hexane per ton of soybeans processed,
    # each splitter sets its own loss before it runs, so the miscella-side loss is removed before E101 uses S100's outlet
    # (a single spec on S101 re-ran S100 after E101 had already used it, booking the loss without removing it)
    @S100.add_specification(run=False)
    def set_hexane_loss_miscella():
        target_loss = S101.loss * C101.ins[0].F_mass / 1000.0 # refer ecxel ref for loss (/1000 is to convert to metric ton as in lit)
        loss_m = alpha * target_loss
        hex_m = S100.ins[0].imass['Hexane']
        S100.split[Hex] = 0.0 if hex_m <= loss_m else min(1.0 - 1e-6, loss_m / hex_m) #split must be in [0,1]
        S100._run()
    @S101.add_specification(run=False)
    def set_hexane_loss():
        target_loss = S101.loss * C101.ins[0].F_mass / 1000.0
        loss_c = (1 - alpha) * target_loss
        hex_c = S101.ins[0].imass['Hexane']
        S101.split[Hex] = 0.0 if hex_c <= loss_c else min(1.0 - 1e-6, loss_c / hex_c)
        S101._run()
        M100._run()
    F101 = units_oil.Desolventizer(
           'F101',
           ins=(S101-1, 'dryer_gas', 'Steam'),
           outs=('toasted_meal', 'desolventizer_vapor', 'emissions'),
           split={solvent_ID: 0.99},
           moisture_content=0.01,
           T=110.0 + 273.15,
           P=101325,                   # DTDC runs near atmospheric (DrumDryer default is 10 atm)
           utility_agent='Steam',
       )
    # Residual hexane in desolventized meal <250 ppm in modern plants (Demarco & Gibon 2020, OCL 27:60, Table 2)
    meal_hexane_ppm = 250.
    # DTDC strips with steam; air only leaks into the solvent system: 1-2.5 m3 air/t seed
    # (Bunge 2007, as cited in Roque et al., IST/Iberol); upper bound used. DrumDryer would otherwise add R*evaporation of air
    air_m3_per_t_seed = 2.5
    @F101.add_specification(run=False)
    def F101_residual_hexane_in_meal():
        F101._run()
        air, meal, vapor = F101.ins[1], F101.outs[0], F101.outs[1]
        air_kg = air_m3_per_t_seed * C101.ins[0].F_mass / 1000. * 1.293   # 1.293 kg/m3 air at 0 °C, 1 atm
        vapor.imass['N2'] -= air.imass['N2']; vapor.imass['O2'] -= air.imass['O2']
        air.imass['N2'] = 0.77 * air_kg; air.imass['O2'] = 0.23 * air_kg   # air mass fractions
        vapor.imass['N2'] += air.imass['N2']; vapor.imass['O2'] += air.imass['O2']
        hex_meal = meal_hexane_ppm * 1e-6 * (meal.F_mass - meal.imass['Hexane'])
        hex_moved = max(0., meal.imass['Hexane'] - hex_meal)   # only strip down to the residual, never add hexane
        meal.imass['Hexane'] -= hex_moved
        vapor.imass['Hexane'] += hex_moved


    H103 = units_oil.MealCooler(
        'H103',
        ins=F101-0,                   
        outs='meal_cooled',
        T=30.0 + 273.15,cool_only=True,
    ) 
    
    E101=bst.MultiEffectEvaporator('E101', ins=S100-1, outs=('E101_l','E101_g'), P=(101325, 73581, 50892, 32777, 20000), V=0.5, V_definition='First-effect',chemical='Hexane',flash=False)# if flash=true all volatilizes will vpaorize we need onlyhexane to evaporate
    #first evaporator uses the V and following evaporators utilizes the heat from the preceeding evaporators and also pressure (cascade effect)and finallly it achieves 96 %, in overll target con wil achieve from end to end not in first effect,First-effect:  V₁ = V (you set)     →  V₂, V₃, … from energy cascade
# Overall:       V₁ + V₂ + … = V    - solver finds V₁ that makes that true
    E101.target_conc=0.96 #refer[20] --> The concentrated miscella exiting the second-stage evaporator is generally 95–98% oil and 2–5% solvent, and approximately 95–110 °C.


    @E101.add_bounded_numerical_specification(x0=1e-3, x1=1.0 - 1e-3, xtol=1e-3, ytol=1e-3, x=0.5,maxiter=100,checkbounds=False)
    def E101_V(V):
        if E101.ins[0].imol['Hexane'] <= 0:
            return 0.0 #for earlier failed/partial passes
        E101.V=V
        E101._run()
        out_mass = E101.outs[0]
        # mass_oil =E101.outs[0].imass['OOO']+E101.outs[0].imass['LLL']+ E101.outs[0].imass['LnLnLn']+E101.outs[0].imass['SSS']+E101.outs[0].imass['NHP']
        mass_oil = sum(E101.outs[0].imass[i] for i in
               ('OOO', 'LLL', 'LnLnLn', 'SSS', 'PPP', 'NHP'))
        den = out_mass.F_mass - out_mass.imass['Water']   # oil+hexane (+other non-water)
        return mass_oil / den - E101.target_conc #oil con with water free basis
    # E101.run_after_specifications = True
    E101_P0=bst.Pump('E101_P0',ins=E101-0,P=101325,)
    E101_P1=bst.Pump('E101_P1',ins=E101-1,P=101325,)
    steam = bst.Stream(
    'steam',
     Water=10,            
    phase='g',
    T=110+273,             # 110 °C, or up to 413.15 for 140 °C used low pressure steam
                 # match E102.P (150 mbar)
    units='kg/hr',
    price=_lps.regeneration_price,   # from process setting
 )
   
    # Miscella finishing: steam + vacuum flash (UA-stable stand-in for steam stripper).
    # Flash Q covers oil sensible heat + Hexane vaporization (no separate H111).
    # P/T from Diaz-Tovar 2010 Table 3; residual Hexane target 0.3 wt% (system_oil / excel).
#     E102_T = 110 + 273.15
#     E102_P = 70000
#     E102 = bst.Stripper(
#     'E102',
#      N_stages=7,# refer[23]        
#     ins=[E101_P0-0,steam], # refer 18
#     outs=['strip_overhead', 'stripped_oil'],#solute =water because already majority of hexane removed uisng MEE so other majority component is water that must removed so we use solute =water to calculate the internal calcs like stage efficiency etc also also its boiling boint is >hexane thus it would be partitoned in significant amount is both phases  
#     P=6000,T=110+273, #110 as per literature and activity coefficent for 110 °C is 0.572 
#     solute="Water",  partition_data={
#           'IDs': ['Hexane', 'Water', 'OOO', 'LLL', 'LnLnLn', 'SSS','NHP'],'K':K_strip,
#         'vapor_chemicals': ['Hexane', 'Water'],
#           'liquid_chemicals': ['OOO', 'LLL', 'LnLnLn', 'SSS','NHP'],
#       },
# )    
#     E102.x_hex_target=0.003
#     # Stripping factor S = K*V/L for steam dose (Douglas / Seider heuristic ~1.2–2)
#     E102.stripping_factor = 1.5

#     @E102.add_specification(run=False)
#     def E102_oil_to_product():
#         feed_oil, stm = M102_strip.ins
#         if feed_oil.isempty() or feed_oil.F_mol <= 0:
#             stm.empty()
#             M102_strip._run()
#             E102._run()
#             return
#         oil_kmol = feed_oil.F_mol - feed_oil.imol['Hexane'] - feed_oil.imol['Water']
#         K_hexane = feed_oil.chemicals.Hexane.Psat(E102_T) / E102_P
#         stm.imol['Water'] = max(0.0, E102.stripping_factor * oil_kmol / max(K_hexane, 1e-12))
#         stm.phase = 'g'
#         stm.T = E102_T
        
#         E102._run()
#         vapor, oil = E102.outs
#         vapor.phase = 'g'
#         oil.phase = 'l'
#         for ID in ('OOO', 'LLL', 'LnLnLn', 'SSS'):
#             oil.imass[ID] += vapor.imass[ID]
#             vapor.imass[ID] = 0.0
#         # Enforce Hexane mass fraction in stripped oil = x_hex_target (0.003)
#         hex_oil = oil.imass['Hexane']
#         non_hex = oil.F_mass - hex_oil
#         if non_hex > 0 and E102.x_hex_target < 1.0:
#             hex_max = E102.x_hex_target * non_hex / (1.0 - E102.x_hex_target)
#             if hex_oil > hex_max:
#                 vapor.imass['Hexane'] += hex_oil - hex_max
#                 oil.imass['Hexane'] = hex_max
    #oleochemical used short cut column to remove heptane from fatty acids and alsomatches biodiesel “vacuum dryer”)
    # After E101_P0; no steam required
    # E102 = bst.SplitFlash(
    #     'E102',
    #     ins=E101_P0-0,
    #     outs=('strip_overhead', 'stripped_oil'),
    #     order=('Hexane', 'Water', 'OOO', 'LLL', 'LnLnLn', 'SSS', 'NHP'),
    #     # fraction of each chemical to vapor [0]
    #     split=(0.999, 0.99, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001),
    #     P=70000,      # ~0.7 bar (or 10000 like biodiesel F401)
    #     T=110 + 273.15,
    #     Q=0,
    # )
    # E102.line = 'Vacuum miscella dryer'
    E102 = bst.Flash(
        'E102',
        ins=E101_P0-0,
        outs=('strip_overhead', 'stripped_oil'),
        # order=('Hexane', 'Water', 'OOO', 'LLL', 'LnLnLn', 'SSS', 'NHP'),
        # fraction of each chemical to vapor [0]
        # split=(0.999, 0.99, 0.0001, 0.0001, 0.0001, 0.0001, 0.0001),
        P=30000,      # ~0.7 bar (or 10000 like biodiesel F401)
        T=130 + 273.15, # for the oil hexane mixture it should boil more than 100 refer excel refer [46]
        # Q=0,
    )
    E102.line = 'Vacuum miscella dryer'
    E102.x_hex_target = 0.003
    
    @E102.add_specification(run=False)
    def E102_hex_target():
        E102._run()
        vapor, oil = E102.outs
        # optional polish to exact 0.3 wt% Hexane in oil
        hex_oil = oil.imass['Hexane']
        non_hex = oil.F_mass - hex_oil
        if non_hex > 0:
            hex_max = E102.x_hex_target * non_hex / (1 - E102.x_hex_target)
            if hex_oil > hex_max:
                vapor.imass['Hexane'] += hex_oil - hex_max
                oil.imass['Hexane'] = hex_max
#     E102 = bst.ShortcutColumn( #stripper failed becuase . K_strip (partition data) — needed for the chemistry
#     'E102',
#     ins=E101_P0-0,
#     outs=('strip_overhead', 'stripped_oil'),
#     LHK=('Hexane', 'OOO'),   # or 'LLL' if preferred heavy key
#     Lr=0.99,                 # Hexane recovery to distillate
#     Hr=0.99,                 # oil recovery to bottoms
#     P=70000,
#     k=1.5,
#     partial_condenser=True,
# )
#     E102.check_LHK = False
#     E102.x_hex_target = 0.003
    
#     @E102.add_specification(run=False)
#     def E102_hex_target():
#         E102._run()
#         vapor, oil = E102.outs
#         hex_oil = oil.imass['Hexane']
#         non_hex = oil.F_mass - hex_oil
#         if non_hex > 0:
#             hex_max = E102.x_hex_target * non_hex / (1 - E102.x_hex_target)
#             if hex_oil > hex_max:
#                 vapor.imass['Hexane'] += hex_oil - hex_max
#                 oil.imass['Hexane'] = hex_max
    E102_P0=bst.IsothermalCompressor('E102_P0',ins=E102-0,P=101325)
    H1=bst.HXutility('H1',ins= E102-1, T=273+30)
    E102_P1=bst.Pump('E102_P1',ins=H1-0,P=101325)
    # =============================================================================
    #Solvent Recovery
    # =============================================================================
        

    # M104=bst.Mixer('M104', ins=(F101-1,E101_P1-0,E102_P0-0),outs='hexane_vapour_with_water_and_noncondensates')
    M104=bst.Mixer('M104', ins=(F101-1,E102_P0-0,E101_P1-0,''),outs='hexane_vapour_with_water_and_noncondensates') # ins[3]: MO flash overhead (D104)
    
   #cooling of vapours to separate hexane 
    F104 = bst.Flash('F104', ins=M104-0, outs=('F104_vent', 'condensate'), P=101325,T=273+25) #TODOshould we recycle this vent gas ? and check for appropriate units because in industry they use minerla oil to abosorb the gases :done
    
    @F104.add_specification(run=False)
    def F104_safe_flash():
        feed = F104.ins[0]
        if feed.isempty() or feed.F_mol <= 0:
            F104.outs[0].empty()
            F104.outs[1].empty()
            return
        F104._run() #why we keep gurard, when empty.recycles caused feed empty supose when empty recycle. eg for extraction whole hexane is from recycel so no feed no hexane vpaours 
    # =============================================================================
    # Mineral oil system (MOS): vent hexane absorption + vacuum flash regeneration of the mineral oil
    # =============================================================================
    # refer [Diaz-Tovar et al. 2010, Braz. J. Chem. Eng. 27(3) Table 3] absorber 5 stages, lean oil 20 °C;
    # rich oil heated to 75 °C, flash at 0.30 bar (steam stripper replaced by Flash for UA stability); MO = n-C15
    # refer [Demarco & Gibon 2020, OCL 27:60] vent leaves solvent recovery 50-70 wt% hexane, MOS brings it to <1 wt%
    # refer [FEDIOL VOC guidance] mineral oil scrubber emissions 0.05-0.15 kg hexane/t seed
    mineral_oil_ID = 'Pentadecane'   # n-C15 proxy for mineral oil (C15-C40 alkanes/cycloalkanes)
    # 50 L mineral oil per m3 circulating gas in an industrial soybean plant (Roque et al.; minimum 25 L/m3, Wegner 2000)
    # mineral_oil_flow = 1350.         # kg/hr circulating mineral oil
    mineral_oil = bst.Stream('mineral_oil', units='kg/hr', price=price['Mineraloil'])   # makeup; ~0 at steady state (no MO loss modeled)
    M107 = bst.Mixer('M107', ins=(mineral_oil, 'lean_oil_recycle'), outs='lean_oil_to_absorber')
    M107.MO_L_per_m3_gas = 25    # UA parameter (25-50 L/m3)
    M107.MO_loss = 0.005            # fraction of circulating oil replaced per pass (degradation); UA parameter
    # @M107.add_specification(run=False)
    # def M107_mineral_oil_makeup():
    #     makeup, recycle = M107.ins
    #     makeup.imass[mineral_oil_ID] = max(0., mineral_oil_flow - recycle.imass[mineral_oil_ID])
    #     M107._run()
    
    
    def mineral_oil_target():
       gas = F104.outs[0]                              # vent vapour entering A104
       if gas.isempty(): return 0.
       V_gas = gas.F_vol                               # m3/hr at vent T, P (30 °C, 1 atm)
       rho_MO = chemicals[mineral_oil_ID].rho('l', 273.15 + 20, 101325)   # kg/m3 at absorber T
       return M107.MO_L_per_m3_gas * 1e-3 * V_gas * rho_MO              # L/m3 -> m3/m3 -> kg/hr

    @M107.add_specification(run=False)
    def M107_mineral_oil_makeup():
       makeup, recycle = M107.ins
       makeup.imass[mineral_oil_ID] = max(0., mineral_oil_target() - recycle.imass[mineral_oil_ID])
       M107._run()
    A104 = bst.Absorber(
        'A104',
        N_stages=5,                    # refer Diaz-Tovar 2010 Table 3 (NABSPC)
        ins=(M107-0, F104-0),          # lean oil enters top, F104 vent gas bottom
        outs=('vent_gas', 'rich_oil'),
        solute='Hexane',
        T=273.15 + 20,                 # refer Diaz-Tovar 2010 (TABSPC); isothermal (adiabatic run gave unstable T excursions)
        P=101325,
    )
    @A104.add_specification(run=False)
    def A104_keep_mineral_oil_liquid():
        # if A104.T is None:   # temperature guard: after a failed sample BioSTEAM rebuilds the stages without T
        A104.T = 273.15 + 20
        for stage in A104.stages: stage.set_specification(B=None, Q=None, T=A104.T, P=A104.P) # to set the absorber in isothermal because every failed run take temp non which makes the unit adiabatic
            #Stage T if temp not fixed the T can jump from T so it failes vle
#
        M107_mineral_oil_makeup()      # lean oil always at mineral_oil_flow, even right after empty_recycles() in agile modes
        # if A104.ins[1].isempty():
        if A104.ins[1].isempty() or A104.ins[0].isempty() or A104.ins[0].F_mol <= 0:
            A104.outs[0].empty()
            A104.outs[1].copy_like(A104.ins[0])
            return# no vent gas on the first pass after empty_recycles(); column cannot solve without gas
                   
        A104._run()
        vent, rich = A104.outs
        rich.phase = 'l'#now for this ssytem it reduced to 0.12kg hexane per ton
        vent.phase = 'g'
        rich.imass[mineral_oil_ID] += vent.imass[mineral_oil_ID] # real mineral oil (C15-C40) is far less volatile than pure C15
        vent.imass[mineral_oil_ID] = 0.
        # M_A104 = bst.Mixer('M_A104', ins=(M107-0, F104-0))
        # A104 = bst.Splitter('A104', ins=M_A104-0, outs=('vent_gas', 'rich_oil'),
        #                     split={'N2': 1, 'O2': 1, 'Water': 1, 'Hexane': 0.02, mineral_oil_ID: 0})
        # A104.vent_target = 0.1    # kg hexane / t seed (FEDIOL 0.05–0.15); UA parameter
        # @A104.add_specification(run=False)
        # def A104_vent_emission():
        #     hexane_in = A104.ins[0].imass['Hexane']
        #     vent_hexane = A104.vent_target * C101.ins[0].F_mass / 1000.
        #     A104.isplit['Hexane'] = min(1., vent_hexane / hexane_in) if hexane_in > 0 else 0.
        #     A104._run()
    # H110 = bst.HXutility('H110', ins=A104-1, outs='rich_oil_heated', T=273.15 + 75) # refer Diaz-Tovar 2010 (TSTP2)
    # MO regeneration: vacuum flash (no live steam) — UA-stable stand-in for the steam stripper.
    # P/T from Diaz-Tovar 2010 (PSTP2 0.30 bar, TSTP2 75 °C). Vent Hexane is a result (FEDIOL 0.05–0.15 kg/t).
    # H110 = bst.HXutility('H110', ins=A104-1, outs='rich_oil_heated', T=273.15 + 130)
    rich_oil_preheated = bst.Stream('rich_oil_preheated')
    # lean_oil_precooled = bst.Stream('lean_oil_precooled')
    D104 = bst.Flash( #falsh removed 80 %
        'D104',
        ins=rich_oil_preheated,
        outs=('MO_stripper_overhead', 'lean_oil'),
        P=30000, #refer 0.30 bar (Diaz-Tovar)
        T=273.15 +130 ,#since 75 deg not stripping hexane from th eminerla oil i changed to 80 why we raise temp use excel refer
    )
    # @D104.add_specification(run=False)
    # def D104_run():
    #     feed = D104.ins[0]
    #     if feed.isempty() or feed.imass[mineral_oil_ID] <= 0:
    #         D104.outs[0].empty()
    #         D104.outs[1].copy_like(feed)
    #         return
    #     D104._run()
    #     vapor, oil = D104.outs
    #     oil.imass[mineral_oil_ID] += vapor.imass[mineral_oil_ID]  # C15-C40 MO << volatile than pure C15
    #     vapor.imass[mineral_oil_ID] = 0.
    # D104_P0 = bst.IsothermalCompressor('D104_P0', ins=D104-0, outs='MO_stripper_vapor', P=101325)
    # D104_P0-0-3-M104                   # Hexane vapor back to the condenser
    
    # MO regeneration: SplitFlash (no steam) — Hexane to vapor, MO stays liquid
    # D104 = bst.SplitFlash(
    #     'D104',
    #     ins=H110-0,
    #     outs=('MO_stripper_overhead', 'lean_oil'),
    #     order=(mineral_oil_ID, 'Hexane', 'Water'),
    #     split=(0.0001, 0.99, 0.99),  # fraction of each to vapor [0] split of hexane correpsonds to emissions of hexane through vent FEDIOL 0.05–0.15 kg/t).ton of seeds UA range of split is 0.8-0.66 which gives 0.05-0.1
    #     P=30000,                      # 0.30 bar (Diaz-Tovar)
    #     T=273.15 + 75,
    #     Q=0,
    # )
    
    @D104.add_specification(run=False)
    def D104_run():
        feed = D104.ins[0]
        if feed.isempty() or feed.imass[mineral_oil_ID] <= 0:
            D104.outs[0].empty()
            D104.outs[1].copy_like(feed)
            return
        D104._run()
        vapor, oil = D104.outs
        oil.imass[mineral_oil_ID] += vapor.imass[mineral_oil_ID]
        vapor.imass[mineral_oil_ID] = 0.
    HX110 = bst.HXprocess(
        'HX110',
        ins=(D104-1, A104-1),
        outs=('lean_oil_cooled' , rich_oil_preheated),
        
        phase0='l',
        phase1='l',
                                       # pinch approach [K]
        # T_lim1=273.15+120,                 # optional: cap rich-oil outlet T
    )
    S107 = bst.Splitter('S107', ins=HX110-0, outs=(1-M107, 'MO_purge'), split=1.)
    @S107.add_specification(run=False)
    def S107_lean_oil_purge():
        oil = S107.ins[0].imass[mineral_oil_ID]
        keep = min(oil, mineral_oil_target())
        S107.split[:] = keep / oil if oil > 0 else 1.
        S107._run()
    D104_P0 = bst.IsothermalCompressor('D104_P0', ins=D104-0, outs='MO_stripper_vapor', P=101325)
    D104_P0-0-3-M104
    # HX110-0-1-M107
    # H109 = bst.HXutility('H109', ins=HX110-0, outs=1-M107, T=273.15 + 20) # lean oil cooled back to absorber T
    # =============================================================================
    # Water-hexane decanter refer Diaz-Tovar 2010 (DECANT ~26.85 °C): condensed water goes to wastewater
    # =============================================================================
    S105 = bst.LiquidsSplitSettler(
        'S105',
        ins=F104-1,
        outs=('dry_hexane', 'decanter_water'),
        split={'Hexane': 0.9999, 'Water': 0.0005}, # hexane/water mutual solubility is very low (~0.01 wt%)
    )
    F104_P=bst.Pump('F104_P',ins=S105-0,outs='solvent_recycle')
#     H105 = bst.HXutility(
#     'H105',
#     ins=F104_P-0,
#     outs='solvent_recycle',
#     T=30 + 273.15,   # recycle / storage T — change as needed
# )
    
    F104_P-0-1-M102

    
    
   
   
    # =============================================================================
    #Protein extraction feeed-dried cake
    # =============================================================================
    #protein extraction unit -->refer covercress_protein 
    
    #protein extraction unit -->2-stage single-solvent extraction to manufacture the actual protein product refer[27]
    
    G201=units_oil.HammerMill('G201', ins=H103-0,outs='grinded_meal')
    fresh_nacl  = bst.Stream('fresh_nacl',  phase='s', units='kg/hr',price=price['NaCl'])   # 
    fresh_NaOH=bst.Stream('fresh_NaOH',units='kg/hr',price=price['NaOH'])
    makeup_water = bst.Stream('makeup_water', phase='l',  units='kg/hr', price=price['Makeup water'])
    M105 = bst.Mixer('M105', ins=(makeup_water, fresh_nacl), outs='0.1M_NaCl_extraction')
    @M105.add_specification(run=False)
    def M105_make_saline():
        water, nacl = M105.ins
        meal=G201.outs[0]
        solid = meal.F_mass 
        solution_vol = 0.01 * solid           # --> 0.01m3 for 1 kg *kg  gives inm3 1 g : 10 mL  ->  0.006 g naCLfor 1 L solution refer[27] and also 10 L/kg = 0.01 m3/kg  -> m3/hr
        nacl.imass['NaCl']  =6 * solution_vol    # 0.1 M ie for 1 m3 its 5.8kg of nacl is required 
        water.imass['Water'] = 1000.0 * solution_vol - nacl.F_mass   # ~1 kg/L solution density
        M105._run()
    
    
    
    H104=bst.HXutility('H104',ins=M105-0,outs='heated_NaCl',T=50+273)
   
    
#refer tutorial mixer settler with model=split does not use lle its just replicates the centrifuge
    # M502=bst.Mixer('M502', ins=(U202-0, U202-1),outs='slurry')
    # M110=bst.Mixer('M110',ins=(U202-0,U202-1),outs='mixed_slurry_centrifuge_1')
   #  U203 = bst.SolidsCentrifuge(
   #     'U203',
   #     ins=(M110-0),                                 # after the extraction the output is in th eform of slurry which then goes into centrifugation and separate into solids
   #     outs=('spent_solids', 'protein_supernatant'), # [0] solids-rich, [1] liquid-rich
   #     split={
   #         # insolubles -> spent solids
   #         'Cellulose': 1.0, 'Hemicellulose': 1.0, 'Lignin': 1.0, 'Ash': 1.0,
   #         # protein: 31% retained in spent solids => 69% to supernatant refer[27]
   #         'Protein': 0.53,          
   #         'NaCl': 0, 'NaOH': 0, 'Glucose': 0.0, 'Sucrose': 0.0, 'Hexane': 0.0,
   #         'OOO': 0.0, 'LLL': 0.0, 'LnLnLn': 0.0, 'SSS': 0.0,
          
   #     },
   #     moisture_content=None,   #TODO check the moisture contetnt                    # wet-cake moisture 
   #     solids=('Cellulose', 'Hemicellulose', 'Lignin', 'Ash', 'Protein'),
   #     centrifuge_type='scroll_solid_bowl',
   # )
    
    
    
    extraction_water = bst.Stream('extraction_water', phase='l', units='kg/hr', price=price['Makeup water'])# TODO later update the price of fresh solvent
    # M107=bst.Mixer('M107',ins=(extraction_water)) #TODO if recycle needed
    # @M107.add_specification(run=False)
    # def M107_make_wash():
    #     wextraction_water = M107.ins
    #     pellet=U203.outs[0].F_mass
    #     water_required = 0.01 * pellet       # 1:10 ratio (use pellet.F_mass - imass['Water'] for dry basis) 10 L/kg = 0.01 m3/kg  -> m3/hr

    #      # PURE water (no NaCl in the wash)
    #                   # pre-heated to 50 C
        
    #     # extraction_water= max(0,water_required)#TODO if we need to recylce
    #     M107._run()
                   
    makeup_water_2 = bst.Stream('makeup_water_2', phase='l',  units='kg/hr', price=price['Makeup water'])
    M106=bst.Mixer('M106',ins=(makeup_water_2,fresh_NaOH), outs='10%_NaOH')
    @M106.add_specification(run=False)
    def M106_make_NaOH():
        water, NaOH = M106.ins
        # Approximate extraction slurry volume ≈ saline volume (meal solids << liquid)
        slurry_vol_L = M105.outs[0].F_vol  #convert m3/h to L/h
        mass_NaOH_required=0.027*slurry_vol_L    # 0.040 kg/L × 1000 L/m³ = 40 kg NaOH   but for neutralization lit says 0.027 kg of NAoh to nuettralize to 7  refer calc 2.77731E-05 mass of naoH required to neutralize 1 L of solution (1 N Naoah)
        total_solution_required = mass_NaOH_required/0.1  # 10 wt % of NaOH is solution so 0.1= mass of NaOH/mass of solution
        M106.ins[1].imass['NaOH']=mass_NaOH_required
        M106.ins[0].imass['Water']=0.90*total_solution_required
        M106._run()
    # Stage 1: meal + saline + NaOH, 2 h @ ~50 °C; MixerSettler = extract + solid/liquid split
    M111 = bst.Mixer('M111', ins=(G201-0, H104-0,), outs='stage1_slurry')
    U202=bst.MixerSettler('U202', ins=(M111-0,M106-0), outs=('protein_extract', 'spent_solids'), mixer_data={'tau': 2.0,               # 2 h stir
                'agitator_kW_per_m3': 1.0,},model='split',settler_data={
                    'split': {
                        'Protein': 0.47,              # 47.0% of feed protein -> supernatant_1, protein recovery into supernatant (set from TT8/Y1126) from refr [27]recovered proterin from the TT8 variety is 50.1 % and also from this 15 fold of extracted protein entered into first stage
                        'Water': 0.90, 'NaCl': 0.90,  #TODO check water splits into extract
                        'Glucose': 0.90, 'Sucrose': 0.90,#TODO checksplits into extract refer[26] - some amount of carboyhydraes are present and also the extract contains water, saline ixture ieNaCl and some glucose and sucrose since it is water and saline soluble
                        'Cellulose': 0.0, 'Hemicellulose': 0.0,
                        'Lignin': 0.0, 'Ash': 0.0,    # insolubles -> spent solids
                        'OOO': 0.01, 'LLL': 0.01,
                        'LnLnLn': 0.01, 'SSS': 0.01,
                    },
                },# from covercress protein.pdf defatted meal has recovery 48-50 % for covercress thus assumed 49%
            )#refer 24
    # M111=bst.Mixer('M111',ins=(U202-0,U202-1),outs='mixed_slurry_centrifuge_2')
   
    # pool the two supernatants
    # M108 = bst.Mixer('M108', ins=(U203-1, U205-1), outs='pooled_supernatant')
    
   
    # @U204.add_specification(run=False)
    # def U204_make_wash():
    #    solids,extraction_water = U204.ins
    #    pellet=U204.ins[0].F_mass
    #    extraction_water= 0.01 * pellet       # 1:10 ratio (use pellet.F_mass - imass['Water'] for dry basis) 10 L/kg = 0.01 m3/kg  -> m3/hr

    #     # PURE water (no NaCl in the wash)
    #                  # pre-heated to 50 C
       
    #    # extraction_water= max(0,water_required)#TODO if we need to recylce
   
    # @U204.add_specification(run=True)
    # def U204_make_wash():
    #     pellet, water = U204.ins
    #     vol_L = 0.01 * pellet.F_mass        # 1:10 ratio (use pellet.F_mass - imass['Water'] for dry basis) 10 L/kg = 0.01 m3/kg  -> m3/hr

    #     U204.ins[1].imass['Water'] = 1.0 * vol_L  # PURE water (no NaCl in the wash)
     
                      # pre-heated to 50 C
   
    # T201=bst.MixTank('T201', ins=(M111-0,M106-0), outs='neutralized_slurry')# to maintian pH the extraction nad centrifugation referred from refer [27] but this neutralization referred from 
    #Pilot plant scale-up of protein extraction by salt solubilization coupled with UF so we refer muconic membrane unit from ethanol_adipic because its uses ultrafilter as cost line
    #moistute content in protein isoalte 4-5 % https://adpi.org/ingredient-resources/whey-protein-isolate/
    #so this sys contain protein in dry basis 98.6 %

    H105=bst.HXutility('H105',ins= extraction_water,outs='heated_water',T=50+273)
    @H105.add_specification(run=False)
    def H105_make_wash():
        
        pellet=U202.outs[1].F_mass
        H105.ins[0].imass['Water']=10 * pellet #->10 L per kg
        # H105.ins[0].imass['Water'] = 1000.0 * vol_m3   #converted to kg from m3 density is 1000kg/m3     # 10 L for 1 kg so 10 kg for 1 kgsolids from stage 1 is washed with water 1:10 ratio (use pellet.F_mass - imass['Water'] for dry basis) 10 L/kg = 0.01 m3/kg  -> m3/hr
        H105._run()
        # U204.ins[1].imass['Water'] = 1.0 * vol_L 
    U208= bst.MixerSettler(
        'U208',
        ins=(U202-1, H105-0),                     # [0] pellet from stage 1, [1] fresh water
        outs=('supernatant_2', 'spent_solids_final'), # [0] extract (collected), [1] raffinate (solids)
        model='split',
        mixer_data={'tau': 1.0, 'agitator_kW_per_m3': 1.0},   # 1 h stir; 250 rpm -> specific power for
        settler_data={'split': {
            'Protein': 0.059,                            # # 5.9% of the entering (pellet) protein -> supernatant_2 also refer word file-protein extraction ~1/15 of SN1 protein; 5.9% of pellet protein
            'Water':0.99,'NaCl':0.99,'NaOH':0.99,'Glucose':0.99,'Sucrose':0.99,'Hexane':0.90,# all water soluble will go to supernantant
            'Cellulose':0.0,'Hemicellulose':0.0,'Lignin':0.0,'Ash':0.0,
            'OOO':0.0,'LLL':0.0,'LnLnLn':0.0,'SSS':0.0,
        }}, #This second stirring
# is basically a water-washing step to further reduce
# saline residue in the spent solids and better prepare
# them for future evaluations. so we split 99 % of salinty
    )
        
    U210 = bst.SolidsCentrifuge(
    'U210',
    ins=U208-1,
    outs=('solids_to_boiler', 'waste_water_to_wwt'),
    split={
        # to solids [0] → boiler
        # 'Enzyme': 1.0,
        'Protein': 1,
        'Cellulose': 1.0, 'Hemicellulose': 1.0, 'Lignin': 1.0, 'Ash': 1.0,
        # stay in water [1] → recycle
        'NaOH': 0, 'Glucose': 0.0, 'Sucrose': 0.0, 'Hexane': 0.0, 'Water': 0.0,'NaCl':0.0#water soluble
    },
    moisture_content=0.05, #since feed has 21 % we asume <half of the feed is goes to cake 
    solids=('Protein', 'Cellulose', 'Hemicellulose', 'Lignin', 'Ash'),
    centrifuge_type='scroll_solid_bowl',
    strict_moisture_content=False,
)
    M203=bst.Mixer('M203',ins=(U202-0,U208-0),outs='mixed_supernantant' )# no recycel because lit uses fresh sline every batch
#     S208 = bst.SolidsCentrifuge(
#     'S208',
#     ins=M203-0,
#     outs=('solids', 'supernantant'),
#     split={
#         # to solids [0] → boiler
#         # 'Enzyme': 1.0,
#         'Protein': 1,
#         'Cellulose': 1.0, 'Hemicellulose': 1.0, 'Lignin': 1.0, 'Ash': 1.0,
#         # stay in water [1] → recycle
#         'NaOH': 1, 'Glucose': 0.9, 'Sucrose': 0.9, 'Hexane': 0.0, 'Water': 0.9,
#     },
#     moisture_content=None,
#     solids=('Protein', 'Cellulose', 'Hemicellulose', 'Lignin', 'Ash'),
#     centrifuge_type='scroll_solid_bowl',
#     strict_moisture_content=False,
# )
#     S206 = bst.Splitter(
#     'S206',
#     ins=U208-1,
#     outs=('protein_water_recycle', 'protein_water_purge'),
#     split=0.90,   # 90% recycle / 10% purge (NaOH + sugar bleed)
# )
    # H108=bst.HXutility('H108', ins=S206-0, outs='cooled_swater', T=50 + 273.15)
    # S206-0-1-M105
   
    # Same downstream as before to remove the NapOH/nacl #refre [44] , Large protein molecules (like 11S cruciferin/glycinin and 2S napin) are retained by the membrane in the retentate
    U206 = units_oil.ProteinUltrafiltration( #liquid feed into ultrafiltration and all insoluble solids already separated through centrigugation refer 44
        'U206',
        ins=M203-0,
        outs=('UF_permeate', 'UF_retentate'), #[44] permeate havethe liquid extract containing dissolved proteins and sugars undergoes ultrafiltration/diafiltration 
    )
  
    # U207 = units_oil.Lyophilizer(
    #     'U207',
    #     ins=U206-1,
    #     outs=(protein_isolate, 'fd_vapor'),
    #     moisture_content=0.001,
    #     T=233.15,
    # )
#     U207 = bst.SolidsCentrifuge(
#     'U207',
#     ins=U206-1,                                    # UF retentate
#     outs=(protein_isolate, 'protein_centrate'),    # [0] product, [1] water
#     split={
#         'Protein': 0.995,      # protein isolate (solids)
#         'Enzyme': 1.0,
#         'Cellulose': 1.0, 'Hemicellulose': 1.0, 'Lignin': 1.0, 'Ash': 1.0,
#         'NaOH': 0.0, 'Glucose': 0.0, 'Sucrose': 0.0, 'Hexane': 0.0, 'Water': 0.0, #glucose, sucose are water soluble
#     },
#     moisture_content=0.10,    # wet protein cake; or None if it crashes
#     solids=('Protein', 'Enzyme', 'Cellulose', 'Hemicellulose', 'Lignin', 'Ash'),
#     centrifuge_type='scroll_solid_bowl',
#     strict_moisture_content=False,
# )
#     U207.line = 'Protein dewatering centrifuge'
    U207 = units_oil.Drying(
    'U207',
    ins=(U206-1, 'protein_dryer_air', 'protein_dryer_natural_gas'),
    outs=(protein_isolate, 'protein_dryer_outlet_air', 'protein_dryer_emissions'),   # IDs distinct from U106 dryer streams
    moisture_content=0.05,
    split={'Hexane': 1.0},   # residual hexane from the meal (Tb 69 °C) flashes off at 80 °C drying; other solutes stay in the isolate
    T=80 + 273.15,
    utility_agent='Steam',
)
 # =============================================================================
 # mix extracted and stripped oil
  # =============================================================================s
#     H108 = bst.HXutility(
#     'H108',
#     ins=E102_P1-0,              # pressed oil (hot from conditioning/press)
#     outs='miscelle_oil_heated',
#     T=80 + 273.15,           # or match E101_P0 ~25–30°C
# )

    M109= bst.Mixer('M109',ins=(U107-0,E102_P1-0),outs='mixed_crude_oil')
    
    #Degumming parameters 
    # CITRIC_G_PER_100G_OIL = 0.63      # 0.05 – 1.2 refer[29] avg-0.63
    # WATER_WT_ON_OIL = 0.02           # 0.01 – 0.03
    # CITRIC_SOLUTION_WT = 0.30        # 30 wt% citric in solution refer[4]
                   
    # DEGUM_TAU_HR = 20. / 60. #refer [4]
    # NHP_WT_ON_OIL = 0.01             # impurity in crude oil oleochemicals
    citric_acid_feed = bst.Stream('citric_acid_feed', units='kg/hr',price=price['citric_acid'])
    # citric_water = bst.Stream('citric_dilution_water', units='kg/hr', price=price['Makeup water'])
    
    degum_water_feed = bst.Stream('degum_water_feed', units='kg/hr', price=price['Makeup water'])
    T100=bst.StorageTank('T100',ins=citric_acid_feed)
    T100.line = 'Citric acid solution storage'
    # H201=bst.HXutility('H201', M109-0, T=273.15 + 80)  # K 80 °C refer [4]
    M201 = bst.Mixer('M201', ins=(T100-0, degum_water_feed), outs='degumming_liquor')

    @M201.add_specification(run=False)
    def dose_degumming_chemicals():
        oil = M109.outs[0]
        nhp_mol = oil.imol['NHP']
        oil_mass = sum(oil.imass[i] for i in ('OOO', 'LLL', 'LnLnLn', 'SSS','PPP'))
        mw_citric = oil.chemicals['Citric_acid'].MW

        # Eq. (1): 1 citric per 6 NHP — stoichiometric dose 
        citric_mol = nhp_mol / 6
        citric_mass = citric_mol * mw_citric

        # 30 wt% citric solution
        # M201.ins[0].imass['Citric_acid'] = citric_mass # we calc citric acid mass per stiochiometry
       
        # M201.ins[0].imass['Water'] = citric_mass * (1 - 0.30) / 0.30
        citric_acid_feed.imass['Citric_acid'] = citric_mass
        citric_acid_feed.imass['Water'] = citric_mass * 0.7 / 0.3
          
        T100._run()
        # Hydration wash water (2 wt% on oil)
        M201.ins[1].imass['Water'] = 0.02 * oil_mass #TODO update the water composition
        M201._run()

    #  Mix feeds 
    M202 = bst.Mixer('M202', ins=(M109-0, M201-0), outs='degumming_feed')
    # H201=bst.HXutility('H201', M202-0, T=273.15 + 80)  # K 80 °C refer [4]
    #  Reactor 
    degumming_rxn = bst.Reaction(
    'Citric_acid + 6 NHP  -> 6.2 PL',  # refre [4] but water moles #TODO update 0.2 moles because non hydrous PL to PL 6>6.2
    reactant='NHP',
    X=1.0,
    check_atomic_balance=False,
)
    
    R201 = bst.SinglePhaseReactor(
        'R201',
        ins=M202-0,
        outs='degumming_slurry',
        reaction=degumming_rxn,
        T=273.15 + 80,
        batch=False,
        tau=20 / 60,   # 20 min refer[4]
    )

    #  Centrifuge
    C201 = bst.LiquidsSplitCentrifuge(
        'C201',
        ins=R201-0,
        outs=('crude_oil_purified', 'degumming_gums'),
        split={
        # outs[0] crude_oil (light / purified oil)
        'OOO': 0.99, 'LLL': 0.99, 'LnLnLn': 0.99, 'SSS': 0.99,'PPP':0.99,
        'Hexane': 0.99,
        # outs[1] degumming_gums (heavy)
        'NHP': 0.001,   # reaction product PL;
        'PL': 0.00,
       
        'Citric_acid': 0.05,
        'Water': 0.02,
    },
    )
   
    # =============================================================================
    # HEFA
    # =============================================================================
    # =============================================================================
    #catlyst recovery 
    # =============================================================================
    cat_fresh = bst.Stream('cat_fresh', units='kg/hr',price=price['Pt/Al2O3'],phase='s')
    cat_recycle = bst.Stream('cat_recycle', phase='s', units='kg/hr',)
    # catalyst_lifetime_hr = 8400  # refer [34] catalyst life is 8400h
    # catalyst_life_yr = 4.0
    # # op_hours_yr = 100 * 24
    # catalyst_lifetime_hr = catalyst_life_yr * 24*100 # #assume HEFA refienry operates 300 days internet syas the catlayst replaces after 3-5 years  yeats 
    
    # M300 = bst.Mixer('M300', ins=(cat_fresh, ''), outs='catalyst_HDO & HI')
    # @M300.add_specification(run=False)
    
    # def adjust_catalyst_makeup():
    #     cat_fresh,cat_recycle=M300.ins
    #     M300.ins[1].imass['Pt/Al2O3']=S302.outs[0].imass['Pt/Al2O3']
    #     feed_R301 = HX301-1
    #     feed_R302 = HX304-1

    #     m_R301 = R301._required_catalyst(feed_R301)
    #     m_R302 = R302._required_catalyst(feed_R302)
    #     m_total = m_R301 + m_R302
    #     M_inventory = m_R301 * R301.tau + m_R302 * R302.tau

       
    #     makeup = M_inventory / catalyst_lifetime_hr
    #     M300.m_total = m_total
    #     M300.makeup = makeup

    #     # recycled = S301.outs[0].imass['Pt/Al2O3']
        
    #     M300.ins[0].imass['Pt/Al2O3'] = makeup   # buy only amortized replacement
    #     M300.ins[1].imass['Pt/Al2O3'] = max(0.0, m_total - makeup)
    #     cat_fresh.phase = 's'
    #     cat_recycle.phase = 's'
    #     # cat_recycle.phase = 's'

    #     M300._run()
    
    
    catalyst_lifetime_hr = 8400  # refer [34] catalyst life is 8400h and also refer 49 where it said with supercritical hexane 1-2 years but without super critical 6 months to 1 years
    M300=bst.Mixer('M300', ins=(cat_fresh,cat_recycle), outs='catalyst_HDO & HI', )
    @M300.add_specification(run=False)
    def adjust_catalyst_makeup():
        feed_R301 = HX301-1
        feed_R302 = HX304-1

        m_R301 = R301._required_catalyst(feed_R301)
        m_R302 = R302._required_catalyst(feed_R302)
        m_total = m_R301 + m_R302
        holdup_hr = R301.tau + R302.tau 

        M_inventory = m_total * holdup_hr 
        makeup = M_inventory / catalyst_lifetime_hr
        if M300.ins[1].isempty():
           M300.ins[1].imass['Pt/Al2O3'] = max(0., m_total - makeup)
        recycled = M300.ins[1].imass['Pt/Al2O3']

        cat_fresh.imass['Pt/Al2O3'] = max(makeup, m_total - recycled)
        cat_fresh.phase = 's'
        M300.m_total = m_total
        M300.makeup = makeup
        M300._run()
# ttoal life time fo catalyst is say 3-5 years so in biosteam TEA is a asteady state analysis we cant estimate the replacemnet cost of cat after 4 years so rather we use the biosteam capcability to find average make up catalyst per hours based on the tot life time
#suppose 5 kg is required to replace we estimate every year 5/life time have to replace and also literature reported since catalyst recovery plant is not on site process"When the platinum-on-alumina catalyst reaches its true end-of-life and can no longer be reactivated, it is unloaded from the reactor and shipped off-site to specialized precious metal reclaimers and catalyst manufacturers. T'
    
    hydrogen_fresh = bst.Stream(
        'hydrogen_fresh',
        Hydrogen=1.0,          # initial guess [kmol/hr]; 
        phase='g',
        units='kmol/hr',
        P=3e6,                   # 30 bar — matches R301 & R401
        price=price['Hydrogen'],
    )
    T102 = units_oil.HydrogenGasStorageTank(
        'T102',
        ins=hydrogen_fresh,
        outs=('H2'),
        tau=7 * 24,              # 7 d inventory — adjust from ref [4]#TODO
        V_wf=0.9,
        vessel_material='Carbon steel',
    )
    
    T102.line = 'H2 storage tank'
  
    M301=bst.Mixer('M301',ins=(T102-0,'',''),outs='H2_supply',)
    @M301.add_specification(run=False)
    def _adjust_H2_flow():
        fresh_h2, h2_rec_hdo, h2_rec_hck = M301.ins
        n_target_R301 = (1 + R301.excess_H2) * R301._required_H2_mol(R301.ins[0])
        n_target_R302 = (1 + R302.excess_H2) * R302._required_H2_mol(R302.ins[0]) 
        n_target=n_target_R301+n_target_R302
        # n_recycle = h2_rec_hdo.imol['Hydrogen'] + h2_rec_hck.imol['Hydrogen']
        n_recycle = S304.outs[1].imol['Hydrogen'] + F306.outs[1].imol['Hydrogen']
        hydrogen_fresh.imol['Hydrogen'] = max(0., n_target - n_recycle)
        hydrogen_fresh.phase = 'g'
        M301._run()
    
    S300=bst.Splitter('S300',ins=M301-0, outs=('H2_HDO','H2_HI'), split=0.5)
    @S300.add_specification(run=False)
    def _adjust_H2_split():
        n_R301 = (1 + R301.excess_H2) * R301._required_H2_mol(R301.ins[0])
        n_R302 = (1 + R302.excess_H2) * R302._required_H2_mol(R302.ins[0])
        n_tot = n_R301 + n_R302
        S300.split = n_R301 / n_tot if n_tot > 0 else 0.5
        S300._run()
        for outs in S300.outs:
            outs.phase = 'g'
        
    K301=bst.IsothermalCompressor('K301',ins=S300-0,P=4e6)
    K302=bst.IsothermalCompressor('K302',ins=S300-1,P=3e6)
    
  
    
    HX_stream_1=bst.Stream('HX_stream_1') #referred Glycerolsis setup with HX from oilcane
    P102=bst.Pump('P102',ins=C201-0, P=4e6)
    HX301=bst.HXprocess('HX301',ins=(HX_stream_1,(P102)-0,),outs=('cooled_R301_effluent', 'R301_preheated_feed'), phase0='l', phase1='l') ##why HX as in the refer [4] process heat recovery is opted to preheat the feed to HDO reactor by utilizing the heat from the outelt
    #phase 0 and 1 =l because we assume no rigours VLE refer tutorial , this is just heat transfer between liquids no flash integration
    # =============================================================================
    # HDO 
    # =============================================================================
    S300_C = bst.Splitter(
    'S300_C',
    ins=M300-0,
    outs=('cat_to_R301', 'cat_to_R302'),
    split=0.5,   # 
)
    @S300_C.add_specification(run=False)
    def _adjust_catalsyt_split():
        feed_R301 = HX301-1
        feed_R302 = HX304-1
        m_R301 = R301._required_catalyst(feed_R301)
        m_R302 = R302._required_catalyst(feed_R302)
        m_total = m_R301 + m_R302
        S300_C.split = m_R301 / m_total if m_total > 0 else 0.5
        S300_C._run()
        for outs in S300_C.outs:
            outs.phase = 's'
           
    R301 = units_oil.Hydrodeoxygenation(
        'R301',
        ins=(HX301-1, K301-0, S300_C-0),
        outs='light_hydrocarbons and vapours',
        T=583.15, P=4e6, tau=2.0,   # refer[4]
        catalyst_wt_frac=0.05,
        excess_H2=0.3,
      #TODO check for exact range of excess H2 check for other lit and set uncertainity range
)
    V301=bst.IsenthalpicValve('V301',ins=R301-0, outs=HX_stream_1, P=1e6, vle=True)
    
    # =============================================================================
    # GasSeparator
    # =============================================================================
    #refer -Process simulation and techno-economic analysi of bio-jet fuel and green diesel production Minimum selling prices fig 1
    F301 = bst.SplitFlash(
    'F301',
    ins=HX301-0,
    outs=('hdo_gases', 'hdo_praffin'),
    split={
        # mostly to vapor (lights)
        'Hydrogen': 0.995,
        'Propane': 0.95,
        'CO': 0.995,
        'CO2': 0.995, #Recovery in 3-phase sepa'rator 99% refer [30]
        # at 25 bar, water stays liquid at high pressure : The boiling point increases to 223.8°C
        'Water': 0.995,
        # mostly to liquid (paraffins + cat)
        'Octadecane': 0.0,
        'Heptadecane': 0.0,
        'Stericacid': 0.0,
        'OOO': 0.0, 'LLL': 0.0, 'LnLnLn': 0.0, 'SSS': 0.0,'PPP': 0.0,
        'Pt/Al2O3': 0.0,
        'NHP': 0.01, 'PL': 0.0,
        'Citric_acid': 0.0,
        'Hexane': 0.995, #why split=1 because in R302 for hexane traces R302 failed to compute molar volume of hexane as it in crtical temp no longer can be in liquid
    },
    P=1e6,              # 
    T=273.15 + 100,       # TODO check later at what temp and pressure flash removes gases from paraffins
    Q=0,
)
    F301.line = 'HDO 3-phase separator'
    
     
    # =============================================================================
    # Dewatering refer [34]
    # =============================================================================
    F302 = bst.Flash(  #to maintian VLE
    'F302',
    ins=F301-0,
    outs=('gas_to_recovery', 'hdo_wastewater'),
    T=273.15 + 28,  # TODO check later at what temp and pressure flash removes gases from paraffins
    P=1e6,
)
     
    # =============================================================================
    # Propane recovery-1 refer[34] #TODOcheck later do we have another option in biosteam to separate gases 
    # =============================================================================
    # V302_g=bst.IsenthalpicValve('V302',ins=F302-0, P=101325, vle=False)
    # V302_l=bst.IsenthalpicValve('V302',ins=F302-1, P=101325, vle=False)
    # S303 =units_oil.PropaneDistillation(
    # 'S303',
    # ins=V302_g-0,
    # outs=('gas_to_recovery', 'propane_'),split={
    #     'Propane': 0.01,     # 90% C3 product (outs[1]) — 
    #     'CO2': 0.9995,         
    #     'CO': 0.995,
    #     'Hydrogen': 0.995,    
    #     'Water': 0.995,
    #     'Hexane': 1, 
    # },
    
# )

#refer gas fermnetaion isentropic compressor is used as gases increase their temp while compreses so cant assume the isothermal isentroipic is adiabatic and then we use HX to cool this matches the reality 
    K1=bst.IsentropicCompressor('K1', ins=F302-0, P=2.5e6, vle=True) #why K1 To condense LPG you need refrigeration (you use T=273-40) and often high pressure (you use K1 to 25 bar before flash).
    T1 = bst.HXutility('T1', ins=K1-0, outs = ['S303_feed_chilled'],T=273-40,)
    S303 = bst.Flash(
    'S303',
    ins=T1-0,
    outs=('fuel_gas_overhead', 'lpg_condensate'),
    P=2.5e6,          # match compressor outlet
  
  Q=0
            # adiabatic flash — VLE at fixed T, P
)
#     #why not shortcut because H₂, CO, CO₂ do not form a liquid phase at any practical column pressure/temperature. They are non-condensables in the model.
# Propane is only significantly in the liquid phase if you compress and refrigerate (your K1 → T1 at −40 °C, 25 bar).
# ShortcutColumn still tries to build stage-by-stage VLE with relative volatility. If a species is only vapor (H₂) or wrongly treated as liquid (your comment on D301 crash), thermodynamics break → infeasible region / enthalpy errors.
# the feed is non-condensable gas + one very light condensable. BioSTEAM’s ShortcutColumn is built for liquid hydrocarbon distillation; 
    K1_l=bst.IsenthalpicValve('K1_l',ins=S303-1,P=1e5)
    K1_g=bst.IsenthalpicValve('K1_g',ins=S303-0,P=1e5)
    S304=bst.Splitter('S304', ins=K1_g-0, outs=('acid_gas','H2_recycle'), split={'Water':0.995, 'CO':0.999,'CO2':0.999,'Hydrogen':0.10})
   
    
    S304-1-1-M301
   
    
   
    # V303=bst.IsenthalpicValve('V303',ins=F301-1,  P=101325, vle=False)
    
    
   
    


#     F303 = bst.SplitFlash(
#     'F303',
#     ins=V303-0,
#     outs=('hdo_water_vapor', 'paraffins_to_isom'),
#     split={
#         'Water': 0.999,
#         'Hydrogen': 0.99,
#         'Propane': 0.99,
#         'CO': 0.99,
#         'CO2': 0.99,
#         'Hexane': 1,
#         'Octadecane': 0.0,
#         'Heptadecane': 0.0,
#         'Stericacid': 0.0,
#         'Pt/Al2O3': 0.00,
#         'OOO': 0.0, 'LLL': 0.0, 'LnLnLn': 0.0, 'SSS': 0.0,
#         'NHP': 0.0, 'PL': 0.0, 'Citric_acid': 0.0,
#     },
#     P=101325,              # ~0.1 bar — biodiesel F401; refer[biodiesel -->systems
#     T=273.15 + 120,        # ~120 °C vacuum dryer — trefer [4]/[30]
#     Q=0,
# )
    # F303.line = 'Paraffin dewatering'
    # F303_1 = bst.SplitFlash(
    # 'F303_1',
    # ins=F303-1,
    # outs=('lights_to_boiler', 'liquid_paraffins_to_pump'),
    # split={
    #     'CO2': 0.999, 'CO': 0.999, 'Hydrogen': 0.01,
    #     'Propane': 0.0, 'Water': 0.0,
    #     # heavy paraffins →0 (stay liquid)
        
    # },
    # P=101325., T=273.15 + 120,
# )
#     P301=bst.IsothermalCompressor('P301',ins=F303-0, P=101325) #since the input is gas so we use isothermal compressor
    # HX303 = bst.HXutility('HX303', ins=F303-1, T=273.15+25, rigorous=False)
    
    S305 = bst.Flash( #why splitter because for R302 the liquid molar enthalpy model failed to  find molar enthalpy for hexane at 523
    'S305',
    ins=F301-1,
    outs=('lights', 'paraffins_to_pump'),
    # split={
    #     'Hexane': 1,      # # why 1 because for R302 the liquid molar enthalpy model failed to  find molar enthalpy for hexane at 523
    #     'Water':0.995,
    #     'CO2': 0.999,
    #     'CO': 0.999,
    #     'Hydrogen': 0.99,
    #     'Propane': 0.99,
    #     # paraffins default 0 stay on outs[1]
    # },
    P=1e6,              # ~0.1 bar — biodiesel F401; refer[biodiesel -->systems
       # T=273.15 + 120,        # ~120 °C vacuum dryer — trefer [4]/[30]
       Q=0,
   
)
    cat_hck = bst.Stream('cat_hck', units='kg/hr', price=price['Pt/Al2O3'])
    # H2=bst.HXutility('H2',ins=S305-1, T=273+40)
  
    P201 = bst.Pump('P201', ins=S305-1, P=3e6) #TODO or valve check later
    
#     M302 = bst.Mixer('M302', ins=(F303_1-1, F302-1), outs='paraffin_feed_hydrocracking')
    
    # HX304 = bst.HXutility('HX304', ins=P201-0, T=273.15 + 250, rigorous=False)
    HX_stream_2=bst.Stream('HX_stream_2') #referred Glycerolsis setup with HX from oilcane
    HX304=bst.HXprocess('HX304',ins=(HX_stream_2,P201-0,),outs=('cooled_R302_effluent', 'R302_preheated_feed'), phase0='l', phase1='l') 
#     # =============================================================================
#     # Hydrocracking/Isomerization
#     # =============================================================================
    R302 = units_oil.Hydrocracking(
    'R302',
    ins=(HX304-1, K302-0, S300_C-1),     # h2 from T602
    outs='hck_effluent',
    T=273.15 + 250, # as refernce [4] suggests 355 C but decane and heptane forms gas at crtical temp which is for hexane-507 K and for decane 618 so for safe choice 250-260 C
    P=3e6, #refer [4]
    tau=1.5,#TODO update 
    catalyst_wt_frac=0.02,
    excess_H2=0.3,
)
    R302.line = 'hydrocracking reactor'
    # @R302.add_specification(run=False)
    # def R302_run():
    #     R302._run()
    #     s = R302.outs[0]
    #     n = s.imol['Hexane']
    #     if n:
    #         s.phases = ('l', 'g')
    #         s.imol['l', 'Hexane'] = 0
    #         s.imol['g', 'Hexane'] = n
    
    V304=bst.IsenthalpicValve('V304',ins=R302-0,outs=HX_stream_2, P=101325)
    V304.line='Depressurizer_R302_out'
    # HX305 = bst.HXutility('HX305', ins=HX304-0, T=273.15 + 98, rigorous=False)
    
    F304 = bst.SplitFlash(
        'F304',
        ins=HX304-0,
        outs=('hck_flash_vapor', 'hck_flash_liquid'),
        split={
            # vapor @ 98 °C, ~1 atm non condensables 
            'Hydrogen': 1,#0.999,why split=1 because when these gases entered into D301 column crash occurs due to presence of these gases in may be liquid state as we unlock the phases of these gases
            'CO2': 1,#0.999,
            'CO': 1,#0.999,
            'Water': 0.95,
            'Propane': 0.99, #refer HRJ camelina all propane in the vapour state is splitted  
            'Heptane': 0.15,     # small flash strip only (Tb ~ 98 °C)#Species	Normal Tb (°C)but according to lit Remove non-condensables (H₂, CO₂, CO), water, propane (and similar lights)
            # Octane # ~126 # Mostly liquid, some vapor
# Propane Tb-42# Essentially all vapor
# Heptane # ~98 # Near boiling → large vapor fraction 
# Nonane # ~151 # Mostly liquid
# Decane# ~174# Almost all liquid
            'Octane': 0.00,
            'Nonane': 0.0,
            'Decane': 0.0,
            # liquid / solids
            'Pt/Al2O3': 0.0,
            'Undecane': 0.00, 'Dodecane': 0.00, 'Tridecane': 0.00,
            'Tetradecane': 0.0, 'Pentadecane': 0.00,
            'Hexadecane': 0.0, 'Heptadecane': 0.0, 'Octadecane': 0.0,
            'IsoOctane': 0.0, 'IsoDecane': 0.00, 'IsoHeptadecane': 0.0,
           
        },
        P=101325,
        T=273.15 + 98,
        Q=0,
    )
    F304.line = 'Post-HydroCrack_gas-liquid separator'
    # HX305 = bst.HXutility(
    # 'HX305',
    # ins=F304-0,
    # T=273.15 + 40,
    # V=0,
    # rigorous=False,
# )
#     # =============================================================================
#     # Propane recovery-2
#     # =============================================================================
    # F305 = units_oil.PropaneDistillation(
    #     'F305',
    #     ins=F304-0,          # or F304-0 if no HX401
    #     outs=('propane', 'h2_co2_co_gas'),
    #     split={
    #         # outs[0] lpg_product (mostly C3)
    #         'Propane': 0.999,      # 92% propane to product
    #         'Hydrogen': 0.0,     # little H2 in LPG
    #         'CO2': 0.0,
    #         'CO': 0.0,
    #         'Water': 0.00,
    #         # lights stay with H2 stream (outs[1])
    #         'Heptane': 0.00,
    #         'Octane': 0.0,
    #     },
    # )
    # F305.line = 'Propane recovery (LPG product)'
    K2=bst.IsentropicCompressor('K2', ins=F304-0, P=2.5e6, vle=True)
    T2 = bst.HXutility('T2', ins=K2-0, outs = ['F305_feed_chilled'],T=273-40,)
    F305 = bst.Flash(
    'F305',
    ins=T2-0,
    outs=('hck_fuel_gas_overhead', 'hck_lpg_condensate'),   # IDs distinct from S303 outlets
    P=2.5e6,          # match compressor outlet
  
 T=273.15 - 40,#make it isothermal if its adiabatic the propane separatin was not adequate in adiabatic condition temp of the oulet increases makes the propane in vapour state.
            # Why flash , because flash establishes single stage equilibrium for even gases unlike shortcut column ie, the compenents should be in the both phases during VLE for flash its not essentila
)
    K3_l=bst.IsenthalpicValve('K3_l',ins=F305-1,P=1e5)
    K3_g=bst.IsenthalpicValve('K3_g',ins=F305-0,P=1e5)
#     # =============================================================================
#     # Hydrogen recovery
#     # =============================================================================
    F306 = bst.Splitter(
    'F306',
    ins=K3_g-0,
    outs=('acid_gas_purge', 'h2_recycle_raw'),
    split={
        # outs[0] acid gas / flare
        'CO2': 0.999,          # 98% CO2 rejected
        'CO': 0.999,
        'Water': 0.90,
        'Hydrogen': 0.03,     # ~3% H2 purge (avoids CO buildup in loop)
        'Propane': 0.999,      # remaining propane split make propane split to 0.999
        'Heptane': 0.99, },
        # outs[1] h2_recycle_raw: mostly H2
        # P=101325,
        # T=273.15 + 98,
        # Q=0,
   
)
    F306.line = 'CO2/CO removal & H2 recovery'
    F306-1-2-M301
    product_storage_T=273+30
    _PRODUCT_TAU_HR = 7 * 24 
    M303=bst.Mixer('M303', ins=(K3_l-0,K1_l-0), outs='propane_mix')
    
    S301 = bst.SolidsCentrifuge(
    'S301',
    ins=F304-1,
    outs=('cat_solids', 'decat_liquid'), # most of HEFA process sets the reaction in the stacked catalyst bed which is permenant cata;syt bed for 3-5 years and regenrated , by shut down the plant and replacent the catalsyt after 5 years
    
    split={'Pt/Al2O3': 1},moisture_content=None,#assume all calatayst is separated if any traces is present in the downstream biosteam model crashes because the model fails to find gas enthalpy of catalsyt
) 
    S302 = bst.Splitter('S302', ins=S301-0, outs=(1-M300, 'spent_catalyst'), split=1.)
    @S302.add_specification(run=False)
    def purge_spent_catalyst():
        cat = S302.ins[0].imass['Pt/Al2O3']
        makeup = float(M300.ins[0].imass['Pt/Al2O3'])
        purge = min(cat, makeup) if cat > 0 else 0.
        S302.split[:] = (1.0 - purge / cat) if cat > 0 else 1.0
        S302._run()
    # HX306=bst.HXutility('HX306', ins=S301-0, outs='cooled_catalsyt', T=273+25)
    # HX306.outs[0].phase = 's'
#     D301 = bst.ShortcutColumn(
#     'D301',
#     ins=S301-1,  # or S401-0 after catalyst removal
#     outs=('light_ends', 'd401_bottoms'),
#     LHK=('Propane', 'Water'), #refer from fig 1 [4] most of propane is distillaed out in first colum
#     Lr=0.99,   # most heptane to bottoms (into naphtha/SAF pool), not light_ends even with Lr and Hr =0.99 no change in results
    
#     Hr=0.95,   # most octane to bottoms too — split C8 later in D302
#     P=101325,
#     k=1.5,
# )
    # D301.check_LHK = False #to ignore the validation check by biosteam whether there any interediate Tb between light nad heavy
    D302 = bst.ShortcutColumn(
    'D302',
    ins=S301-1,                    # d401_bottoms
    outs=('D302_distillate', 'd302_bottoms'),
    LHK=('IsoNonane','Decane'),
    # LHK=('Heptane', 'Octane'), #refer table 2  [4] naptha C5-C7 LK = last carbon number in that product C7 (Heptane).HK = first carbon number of the next product  C8 (Octane) for SAF.
    Lr=0.54,    # 51.62% IsoNonane distillate --> this is from refer[converion pathway], TODO why we assume Lr=0.99 in from source isonnane distillate 51.62 and since heptane is more volatile than isonoane so Lr=0.99
    Hr=0.9456,    # 94.56% Decane bottoms (5.44% in distillate) 100-5.44=94.56
    P=101325, # for this system cut defeinition heptane whould leave to distillate we assumed the light naptha (C5-C7) is recovered from the heavy key 
    k=1.5,
)
    D302.check_LHK = False
#     D302 = bst.ShortcutColumn(
#     'D302',
#     ins=D301-1,                    # d401_bottoms
#     outs=(naphtha_product, 'd302_bottoms'),
#     LHK=('IsoNonane', 'Decane'),
#     Lr=0.5162,    # 51.62% IsoNonane distillate
#     Hr=0.9456,    # 94.56% Decane bottoms (5.44% in distillate) 
#     P=101325,
#     k=1.5,
# )
#     D302.check_LHK = False
    D303 = bst.ShortcutColumn(
    'D303',
    ins=D302-1,                    # d402_bottoms
    outs=('D303_distilalte', 'D303_bottoms'),
    LHK=('IsoPentadecane','Heptadecane'),  # C16 / C17 cut when i check the entire components in the light and heavy keys in LHK L have to be higher component that needs to be in the overhead
    Lr=0.995,                         # C16 and lighter  distillate (SAF) C8-C16
    Hr=0.92,                         # C17 bottoms (diesel)C17-C22 
    P=101325,                          # mild vacuum (optional)
    k=1.5,
)
    D303.check_LHK = False
    # product_storage_T=273+30
    # _PRODUCT_TAU_HR = 7 * 24           
    HX305=bst.HXutility(
        'HX305', ins=D302-0, outs='naphtha_product_cooled',
        T=product_storage_T, V=0, rigorous=False,
    )
    HX306 = bst.HXutility(
        'HX306', ins=D303-0, outs='SAF_cooled',
        T=product_storage_T, V=0, rigorous=False,
    )
    HX307 = bst.HXutility(
        'HX307', ins=D303-1, outs='green_diesel_cooled',
        T=product_storage_T, V=0, rigorous=False,
    )
    # HX301p = bst.HXutility('HX301p', ins=D301-0, T=273.15 -40, V=0, rigorous=False)
    HX302 = bst.HXutility('HX302', ins=M303-0,outs='propane_cooled', T=273.15 -40, rigorous=False) # biosteam uses the ethylen as cooling agent so CWP cost  is 0
    # M304=bst.Mixer('M304', ins=(HX302-0,D301-0), outs='propane_mix_from D301 and M303')
    # 
    T600 = bst.StorageTank(
        'T600', ins=HX302-0, outs=propane,
        tau=_PRODUCT_TAU_HR, V_wf=0.9,
    )
    T600.line='propane product storage'
    T601 = bst.StorageTank(
        'T601', ins=HX305-0, outs=naphtha_product,
        tau=_PRODUCT_TAU_HR, V_wf=0.9,
    )
    T601.line = 'Naphtha product storage'
    T602 = bst.StorageTank(
        'T602', ins=HX306-0, outs=SAF,
        tau=_PRODUCT_TAU_HR, V_wf=0.9,
    )
    T602.line = 'SAF product storage'
    T603 = bst.StorageTank(
        'T603', ins=HX307-0, outs=green_diesel,
        tau=_PRODUCT_TAU_HR, V_wf=0.9,
    )
    T603.line = 'Green diesel product storage'

    # =============================================================================
    # Wastewater treatment & facilities 
    # =============================================================================

    M501 = bst.Mixer('M501', ins=('',U206-0,
        # U206-0,          # UF permeate (saline protein wastewater)
        #U207-1,          # lyophilizer vapor (mostly water) remived as vents 
        C201-1,          #degumming _gums from centrifuge
         U210-1,
        #A104-0,          # vent gas after mineral oil absorber, removed as vent the hexane removed should comes under the range of 0.05-0.15kg hexane per ton of soybean refer 
        S105-1,          # decanter water from water-hexane separation
         F302-1, # waster water from the splitter which splits water from the vaoprs
       
    ), outs='process_wastewater')

    @M501.add_specification(run=False)
    def M501_spec():
        for i in M501.ins:
            i.phase = 'l'
        M501._run()

    wastewater_treatment_sys = bst.create_wastewater_treatment_system(
        ins=M501-0, # same like SA blowdown mixer is wired to M501  M501-0 waster water from units
        mockup=True,
        area=500,
    )
    for ui in wastewater_treatment_sys.units:
        if type(ui).__name__ == 'SludgeCentrifuge': # in the module conventional in WWS_sys there is default sludgecentrifuge moisture ocntent i s0.79 but for this sys BIOSTEAM crash dude to infeabile moisture content (could be becuase of mor eoil and sucrose) so we set the MC to 0.55
           ui.strict_moisture_content = False
           ui.moisture_content = 0.55   # 
    sludge = wastewater_treatment_sys.get_outlet('sludge')
    biogas = wastewater_treatment_sys.get_outlet('biogas')
    RO_water = wastewater_treatment_sys.get_outlet('RO_treated_water')
    MX = bst.Mixer('MX401', ['', ''])
    M510 = bst.Mixer('M510', ins=(
        U103-1,          # cleaning reject (Debris)
        U102-1,          # screen overs
        U210-0,         # final protein-extraction spent solids (fiber/meal)
        # U208-1,
        sludge,          # WWT sludge → boiler fuel (oilcane pattern)
       # hexane from S305
        
    ), outs='wastes_to_boiler')

    @M510.add_specification(run=False)
    def M510_spec():
        for i in M510.ins:
            i.phase = 'l'   # same as succinic
        M510._run()
      
    # =============================================================================
    # i acid gas mainly H2, propane are combustible which  combusted in flare before venting making  refer [33]
    # =============================================================================
    # M511 = bst.Mixer(
    #     'M511',
    #     ins=(biogas),#F306-0,S304-0,S305-0,),
    #     outs='fuel_gas_to_boiler',
    # )
    # @M511.add_specification(run=False)
    # def M511_spec():
    #     M511.ins[0].phase = 'g'
    #     M511.ins[1].phase = 'g'
    #     M511._run()
    #     M511.outs[0].phase = 'g'
    create_facilities(
        solids_to_boiler=M510-0,
        gas_to_boiler=biogas, #M511-0,
        process_water_streams=[
            makeup_water,    # saline makeup (M105)
            makeup_water_2,    # NaOH neutralization makeup (M106)
            extraction_water,  # stage-2 wash water (H105)
            degum_water_feed,
        ],
        feedstock=raw_seed,    # scales CIP, plant air, fire water
        RO_water=RO_water,
        recycle_process_water=MX-0,   # no process-water recycle yet (succinic uses empty MX) #TODO update
       blowdown_to_wastewater=M501.ins[0],  # Waste water from BT + CT blowdown back to WWT
        BT_area=700,
        area=900,
    )
    
    # HXN = bst.HeatExchangerNetwork('HXN1001',
    #                                         ignored=[HX301,HX304,H103,H104,H106,H107,HX110],#HX304], H109/H110: mineral oil loop re-run inside the D104 steam spec; H103 (solid meal), H104 (NaOH/sugar water) and H106/H107 (enzyme slurry with solids, NaOH, trace TAGs) fail VLE in pinch analysis
    #                                           cache_network=False,
    #               )
    # def HXN_no_run_cost():
    #     HXN.heat_utilities = []
    #     HXN._installed_cost = 0.
    # # Avoid pinch divide-by-zero on bad UA samples (other BPs do this for robust UA)
    # HXN._cost = HXN_no_run_cost
    # HXN.energy_balance_percent_error = 0.
    # HXN.new_HXs = HXN.new_HX_utils = []
    
   #why we igore H103, H106,H107 whihc involves the solids HXN only networks streams that are real liquids/vapors. that is HXN uses vle to find the bubble point to determine if there is any phase changes so HXN uses enthalpy and ppressure flash the stream find the temp and check whether the tmep matches the stream outlet temp to check any vapours
#HXN caclautes cost based on the how much heat it should add or remove that is whether the temp of hot stream is enough to hot other stream so the HXN collects heat and Temp data tp find the cost of new network of heat excahngers if it is solids it cant do the purpose because HXN uses VLE 
#HXN uses bubble point for correct T , heta data which solids does not have because ho HXN works it check the enthalpy and pressure of that given stream not the listed temp and check which state it is whetehr vapor or liquid 

oil_extraction_sys = create_covercress_oil_sys(ins=[feed], mockup=False)
# default recycle tolerance (1 kmol/hr, 1%) let the ~8,800 kg/hr hexane loop stop ~50 kg/hr off, which is ~5x the makeup;
# tighter tolerance applied to all subsystems so one simulate() converges the solvent loop (rmol=1e-5 broke UA samples; 1e-4 is robust)
oil_extraction_sys.set_tolerance(mol=1e-2, rmol=1e-3,)#Hexane makeup and its cost are overstated
oil_extraction_sys.simulate()

u = oil_extraction_sys.flowsheet.unit
s=oil_extraction_sys.flowsheet.stream

# =============================================================================
# TEA — SAF MPSP & feedstock MFPP
# =============================================================================
from biorefineries.tea.cellulosic_ethanol_tea import create_cellulosic_ethanol_tea

num_sims = 3 #Run the full flowsheet 5 times before TEA. Recycles (Hexane, H₂, catalyst, water) often need several passes to settle;
num_solve_tea = 3 #Call solve_price 3 times. Break-even price changes revenue --.can change TEA cash flows / related terms; iterating a few times tightens the price.

feedstock = feed
SAF = s.SAF
protein_isolate = s.protein_isolate
naphtha_product = s.naphtha_product
green_diesel = s.green_diesel
propane = s.propane

BT = next((ui for ui in oil_extraction_sys.units
           if isinstance(ui, bst.BoilerTurbogenerator)), None)

get_flow_dry_tpd = lambda: feedstock.F_mass * 24 / 907.185

def set_market_prices():
    """Reset only feed + products (other feeds keep price= from Stream creation)."""
    feedstock.price = price['Soybean']
    SAF.price = price['SAF']
    protein_isolate.price = price['protein_isolate']
    naphtha_product.price = price['Naptha']
    green_diesel.price = price['Green_diesel']
    propane.price = price['Propane']

    if BT is not None:
        BT.natural_gas_price = price['Natural gas']
        if len(BT.ins) > 4:
            BT.ins[4].price = price['Lime']


OSBL_units = bst.get_OSBL(oil_extraction_sys.cost_units)

saf_tea = create_cellulosic_ethanol_tea(
    oil_extraction_sys,
    OSBL_units=OSBL_units,
)
saf_tea.IRR = 0.10
saf_tea.operating_days =330 # CoverCress-only season assumed 100 d (harvest May-June); agile year (system_agile) adds 200 d soybean
saf_tea.income_tax = 0.21
saf_tea.duration = (2016, 2046)
saf_tea.labor_cost = 3212962 * get_flow_dry_tpd() / 2205
if BT is not None:
    saf_tea.boiler_turbogenerator = BT


# def solve_scenario(stream_to_solve, label=''):
   
#     for _ in range(num_sims):
#         oil_extraction_sys.simulate()
        
#     # BioSTEAM pattern (cane, abm): solve_price returns the break-even price without changing stream.price,
#     # so the other streams (SAF, co-products, feedstock) stay at market price
#     break_even = saf_tea.solve_price(stream_to_solve)
#     # print(f'\n{label} ')
#     # print(f'  Stream     : {stream_to_solve.ID}')
#     # print(f'  Break-even : ${break_even:.4f}/kg')
#     # print(f'  NPV        : ${saf_tea.NPV:,.0f}')
#     return break_even
def solve_scenario(stream_to_solve, label=''):
    for _ in range(num_sims):
        oil_extraction_sys.simulate()
    for _ in range(num_solve_tea):
        stream_to_solve.price = saf_tea.solve_price(stream_to_solve)
    return stream_to_solve.price


# def get_SAF_MPSP():
#     return solve_scenario(SAF, label='Scenario A: SAF MPSP')
SAF_liquid_density= 0.78 
def saf_price_per_L(price_per_kg, rho_kg_per_L=SAF_liquid_density):
    """Convert SAF price from $/kg to $/L at liquid reference density."""
    return price_per_kg * rho_kg_per_L
def get_SAF_MPSP():
    mpsp_kg = solve_scenario(SAF, label='Scenario A: SAF MPSP')
    mpsp_L = saf_price_per_L(mpsp_kg)
    print(f'  Break-even : ${mpsp_L:.4f}/L  (${mpsp_kg:.4f}/kg)')
    return mpsp_kg, mpsp_L   # or return mpsp_L only if you prefer
def get_feedstock_MFPP():
    for _ in range(num_sims):
        oil_extraction_sys.simulate()
    mfpp = saf_tea.solve_price(feedstock)   # SAF and co-products at market price

    # print('\nScenario B: feedstock MFPP (separate from VOC above)')
    # print(f'  Stream              : {feedstock.ID}')
    # print(f'  Max feedstock price : ${mfpp:.4f}/kg')
    # print(f'  Reference feedstock : ${price["Feedstock"]:.4f}/kg')
    # print(f'  NPV @ MFPP solve    : ${saf_tea.NPV:,.0f}')
    return mfpp



def simulate_print(MSP_SAF):
    MSP_SAF_L = saf_price_per_L(MSP_SAF)
    market_SAF_L = saf_price_per_L(price['SAF'])
    # print('\n TEA SUMMARY ')
    # print(f'FCI                 : ${saf_tea.FCI/1e6:.2f} MM$')
    # print(f'Material cost       : ${saf_tea.material_cost/1e6:.2f} MM$/yr')
    # print(f'Utility cost        : ${saf_tea.utility_cost/1e6:.2f} MM$/yr')
    # print(f'AOC                 : ${saf_tea.AOC/1e6:.2f} MM$/yr')
    # print(f'\nSAF MPSP            : ${MSP_SAF_L:.4f}/L')
    # print(f'Market SAF          : ${market_SAF_L:.4f}/L')
    # # print(f'  Profitable?       {MSP_SAF <= price["SAF"]}')
    # # print(f'\nMax feedstock price : ${MFPP:.4f}/kg')
    # print(f'Reference feedstock : ${price["Feedstock"]:.4f}/kg')
    # print(f'  Affordable?       {MFPP >= price["Feedstock"]}')
 # def simulate_print(MSP_SAF, MFPP):
 #     MSP_SAF_L = saf_price_per_L(MSP_SAF)
 #     market_SAF_L = saf_price_per_L(price['SAF'])
 #     print('\n TEA SUMMARY ')
 #     print(f'FCI                 : ${saf_tea.FCI/1e6:.2f} MM$')
 #     print(f'Material cost       : ${saf_tea.material_cost/1e6:.2f} MM$/yr')
 #     print(f'Utility cost        : ${saf_tea.utility_cost/1e6:.2f} MM$/yr')
 #     print(f'AOC                 : ${saf_tea.AOC/1e6:.2f} MM$/yr')
 #     print(f'\nSAF MPSP            : ${MSP_SAF_L:.4f}/L')
 #     print(f'Market SAF          : ${market_SAF_L:.4f}/L')
 #     # print(f'  Profitable?       {MSP_SAF <= price["SAF"]}')
 #     # print(f'\nMax feedstock price : ${MFPP:.4f}/kg')
 #     print(f'Reference feedstock : ${price["Feedstock"]:.4f}/kg')
 #     # print(f'  Affordable?       {MFPP >= price["Feedstock"]}')
      


def run_tea():
    set_market_prices() #for the basleine prices as inital guess
    oil_extraction_sys.simulate()
    print(f'FCI: ${saf_tea.FCI/1e6:.2f} MM$')

    MSP_SAF_kg, MSP_SAF_L = get_SAF_MPSP()
    MFPP = get_feedstock_MFPP()
    # simulate_print(MSP_SAF_kg, MFPP)
    # return MSP_SAF_L, MFPP   # primary result in $/L
    simulate_print(MSP_SAF_kg)
    op_hr = saf_tea.operating_hours
    print(f'\nTotal material: ${saf_tea.material_cost/1e6:.3f} MM$/yr  '
          f'(${saf_tea.material_cost/op_hr:.1f} USD/hr)')
    print('\n--- Material cost by feed stream ---')
    for s in sorted(oil_extraction_sys.feeds, key=lambda x: -x.cost):
        if s.price and s.F_mass > 0 and abs(s.cost) > 1e-6:
            print(f'  {s.ID:22s}  {s.F_mass:10.1f} kg/hr  '
                  f'${s.price:8.4f}/kg  ${s.cost:8.2f}/hr  '
                  f'${s.cost*op_hr/1e6:6.3f} MM$/yr')
    # MFPP = get_feedstock_MFPP()
    return MSP_SAF_L, MFPP
    


# Only when this file is run directly (not when imported by system_agile / model_agile / UA):
# TEA solve and the breakdown Excel/PNG export
if __name__ == '__main__':
    MSP_SAF, MFPP = run_tea()
    from biorefineries.covercress import tea_alkaline as cc_tea
    cc_tea.setup(oil_extraction_sys, saf_tea, BT)
    cc_tea.TEA_breakdown(print_output=True, fractions=False)
    cc_tea.plot_breakdown(path='covercress_TEA_breakdown_soy_alkaline.png', fraction=True, show=True)
    cc_tea.export_excel('covercress_TEA_breakdown_soy_alkaline_abs.xlsx', fraction=False)
    cc_tea.export_excel('covercress_TEA_breakdown_soy_alkaline_fractions.xlsx', fraction=True)
# %% LCA — SAF GWP (succinic pattern)
from biorefineries.covercress.lca import CovercressLCA
GWP = 'GWP 100yr'
bst.settings.define_impact_indicator(key=GWP, units='kg*CO2e')


# Functional unit: kg SAF/h (all hydrocarbons in SAF stream)
SAF_product_IDs = [ID for ID in SAF.chemicals.IDs if SAF.imass[ID] > 1e-9]

CT = next((ui for ui in oil_extraction_sys.units if isinstance(ui, bst.CoolingTower)), None)
CWP = next((ui for ui in oil_extraction_sys.units if isinstance(ui, bst.ChilledWaterPackage)), None)

covercress_LCA = CovercressLCA(
    system=oil_extraction_sys,
    CFs=CFs,
    feedstock=feedstock,
    feedstock_ID='Soybean',
    input_biogenic_carbon_streams=[feedstock],   # biogenic C from seed
    main_product=SAF,
    main_product_chemical_IDs=SAF_product_IDs,
    by_products=[protein_isolate, naphtha_product, green_diesel, propane],
    boiler=BT,
    cooling_tower=CT,
    chilled_water_processing_units=[CWP] if CWP else [],
    has_turbogenerator=BT.power_utility.production > 0 if BT else False,
    add_EOL_GWP=True,   # coproduct carbon credited at end-of-life (succinic default)
)
def _op_hours():
    return float(saf_tea.operating_days) * 24.0

def _saf_kg_h():
    return float(SAF.F_mass)

def _mat_gwp_h(chem_ID):
    """kg CO2e/h for one purchased material (CovercressLCA breakdown)."""
    bd = covercress_LCA.get_material_impact_breakdown(covercress_LCA.GWP_key)
    return float(bd.get(chem_ID, 0.0) or 0.0) * _saf_kg_h()

def _mat_fec_h(chem_ID):
    """MJ/h for one purchased material."""
    bd = covercress_LCA.get_material_impact_breakdown(covercress_LCA.FEC_key)
    return float(bd.get(chem_ID, 0.0) or 0.0) * _saf_kg_h()

# --- GWP [kg CO2e/h] and [kg CO2e/yr] ---
def feedstock_GWP_h():
    return float(covercress_LCA.feedstock_GWP) * _saf_kg_h()

def material_GWP_h():
    return float(covercress_LCA.material_GWP) * _saf_kg_h()

def hydrogen_GWP_h():   return _mat_gwp_h('Hydrogen')
def hexane_GWP_h():     return _mat_gwp_h('Hexane')
def NaOH_GWP_h():       return _mat_gwp_h('NaOH')
def NaCl_GWP_h():     return _mat_gwp_h('NaCl')
def citric_GWP_h():     return _mat_gwp_h('Citric_acid')
def Pt_GWP_h():         return _mat_gwp_h('Pt/Al2O3')
def NG_steam_GWP_h():   return float(covercress_LCA.natural_gas_GWP) * _saf_kg_h()
def NG_drying_GWP_h():  return _mat_gwp_h('CH4')
def net_elec_GWP_h():   return float(covercress_LCA.net_electricity_GWP) * _saf_kg_h()
def direct_GWP_h():     return float(covercress_LCA.direct_non_biogenic_emissions_GWP) * _saf_kg_h()

# Annual wrappers (names match model_agile metrics where useful)
def feedstock_GWP_yr():  return feedstock_GWP_h() * _op_hours()
def material_GWP_yr():   return material_GWP_h() * _op_hours()
def hydrogen_GWP_yr():   return hydrogen_GWP_h() * _op_hours()
def hexane_GWP_yr():     return hexane_GWP_h() * _op_hours()
def NaOH_GWP_yr():       return NaOH_GWP_h() * _op_hours()
def NaCl_GWP_yr():     return NaCl_GWP_h() * _op_hours()
def citric_GWP_yr():     return citric_GWP_h() * _op_hours()
def Pt_GWP_yr():         return Pt_GWP_h() * _op_hours()
def NG_steam_GWP_yr():   return NG_steam_GWP_h() * _op_hours()
def NG_drying_GWP_yr():  return NG_drying_GWP_h() * _op_hours()
def net_elec_GWP_yr():   return net_elec_GWP_h() * _op_hours()
def direct_GWP_yr():     return direct_GWP_h() * _op_hours()

# Soy-only: keep these aliases so a thin model can import the same names as agile
def soybean_feedstock_GWP_yr(): return feedstock_GWP_yr()
def covercress_feedstock_GWP_yr(): return 0.0  # no CoverCress season

# --- FEC [MJ/h] and [MJ/yr] ---
def feedstock_FEC_h():
    if hasattr(covercress_LCA, 'feedstock_FEC'):
        return float(covercress_LCA.feedstock_FEC) * _saf_kg_h()
    return float(
        covercress_LCA.get_complex_feed_impact_by_ID(
            covercress_LCA.FEC_key, covercress_LCA.feedstock_ID
        )
    )

def material_FEC_h():
    return float(covercress_LCA.get_material_impact(covercress_LCA.FEC_key)) * _saf_kg_h()

def hydrogen_FEC_h():   return _mat_fec_h('Hydrogen')
def hexane_FEC_h():     return _mat_fec_h('Hexane')
def NaOH_FEC_h():       return _mat_fec_h('NaOH')
def NaCl_FEC_h():     return _mat_fec_h('NaCl')
def citric_FEC_h():     return _mat_fec_h('Citric_acid')
def Pt_FEC_h():         return _mat_fec_h('Pt/Al2O3')
def NG_steam_FEC_h():
    return float(covercress_LCA.get_natural_gas_impact(covercress_LCA.FEC_key)) * _saf_kg_h()
def NG_drying_FEC_h():  return _mat_fec_h('CH4')
def net_elec_FEC_h():
    return float(covercress_LCA.get_net_electricity_impact(covercress_LCA.FEC_key)) * _saf_kg_h()

def feedstock_FEC_yr():  return feedstock_FEC_h() * _op_hours()
def material_FEC_yr():   return material_FEC_h() * _op_hours()
def hydrogen_FEC_yr():   return hydrogen_FEC_h() * _op_hours()
def hexane_FEC_yr():     return hexane_FEC_h() * _op_hours()
def NaOH_FEC_yr():       return NaOH_FEC_h() * _op_hours()
def NaCl_FEC_yr():     return NaCl_FEC_h() * _op_hours()
def citric_FEC_yr():     return citric_FEC_h() * _op_hours()
def Pt_FEC_yr():         return Pt_FEC_h() * _op_hours()
def NG_steam_FEC_yr():   return NG_steam_FEC_h() * _op_hours()
def NG_drying_FEC_yr():  return NG_drying_FEC_h() * _op_hours()
def net_elec_FEC_yr():   return net_elec_FEC_h() * _op_hours()

def soybean_feedstock_FEC_yr(): return feedstock_FEC_yr()
def covercress_feedstock_FEC_yr(): return 0.0

def agile_FEC_yr():
    """Total FEC [MJ/yr] — name kept for model metric compatibility."""
    return float(covercress_LCA.FEC) * _saf_kg_h() * _op_hours()

def net_power_kWh_yr():
    """Net power [kWh/yr] = (production − consumption) [kW] × hours."""
    pu = oil_extraction_sys.power_utility
    return float(pu.production - pu.consumption) * _op_hours()

def get_year_breakdown(impact='GWP'):
    """Category burdens [per kg SAF] for plots / checks."""
    m_saf = _saf_kg_h() * _op_hours()
    if m_saf <= 0:
        raise ValueError('SAF annual mass is 0; simulate first')
    if impact == 'GWP':
        return {
            'soybean feedstock': feedstock_GWP_yr() / m_saf,
            'citric acid': citric_GWP_yr() / m_saf,
            'hexane': hexane_GWP_yr() / m_saf,
            'hydrogen': hydrogen_GWP_yr() / m_saf,
            'platinum on alumina': Pt_GWP_yr() / m_saf,
            'NaOH': NaOH_GWP_yr() / m_saf,
            'NaCl': NaCl_GWP_yr() / m_saf,
            'natural gas\n(for steam generation)': NG_steam_GWP_yr() / m_saf,
            'natural gas\n(product drying)': NG_drying_GWP_yr() / m_saf,
            'net electricity': net_elec_GWP_yr() / m_saf,
            'direct non-biogenic\nemissions': direct_GWP_yr() / m_saf,
        }
    return {
        'soybean feedstock': feedstock_FEC_yr() / m_saf,
        'hexane': hexane_FEC_yr() / m_saf,
        'hydrogen': hydrogen_FEC_yr() / m_saf,
        'platinum on alumina': Pt_FEC_yr() / m_saf,
        'NaOH': NaOH_FEC_yr() / m_saf,
        'NaCl': NaCl_FEC_yr() / m_saf,
        'citric acid': citric_FEC_yr() / m_saf,
        'natural gas\n(for steam generation)': NG_steam_FEC_yr() / m_saf,
        'natural gas\n(product drying)': NG_drying_FEC_yr() / m_saf,
        'net electricity': net_elec_FEC_yr() / m_saf,
        'direct non-biogenic\nemissions': 0.0,
    }

def print_carbon_and_gwp(lca=None):
    """Collect C from feeds, products, emissions; print GWP breakdown."""
    if lca is None:
        lca = covercress_LCA
    CO2_MW = lca.chemicals.CO2.MW
    fq = lca.functional_quantity_per_h  # kg SAF/h

    def co2eq_rate(stream):
        return stream.get_atomic_flow('C') * CO2_MW

    C_in = sum(s.get_atomic_flow('C') for s in lca.feeds)
    C_products = sum(s.get_atomic_flow('C') for s in lca.products)
    C_emissions = sum(s.get_atomic_flow('C') for s in lca.emissions)

    # print('\n--- Carbon balance ---')
    # print(f'C in (feeds)      : {C_in:.1f} mol-C/h')
    # print(f'C in products     : {C_products:.1f} mol-C/h')
    # print(f'C in emissions    : {C_emissions:.1f} mol-C/h')
    # print(f'Closure (out/in)  : {(C_products + C_emissions) / C_in:.4f}')
    # print(f'SAF flow          : {fq:.2f} kg/h')

    # print('\n--- Emission streams (CO2-eq from C) ---')
    # for stream in lca.emissions:
    #     if stream.get_atomic_flow('C') > 1e-6:
    #         print(f'  {stream.ID:30s}  {co2eq_rate(stream):10.1f} kg CO2-eq/h')

    # print('\n--- GWP per kg SAF ---')
    # print(f'  Total GWP              : {lca.GWP:.3f} kg CO2-eq/kg')
    # print(f'  Feedstock              : {lca.feedstock_GWP:.3f}')
    # print(f'  Materials              : {lca.material_GWP:.3f}')
    # print(f'  Net electricity        : {lca.net_electricity_GWP:.3f}')
    # print(f'  Direct emissions (gross): {lca.direct_emissions_GWP:.3f}')
    # print(f'  Non-biogenic (+ EOL)   : {lca.direct_non_biogenic_emissions_GWP:.3f}')
    # print(f'  System C balance (LCA) : {lca.system_carbon_balance:.4f}')

# %% Allocation — hybrid (protein → SPI) + energy / mass / economic
# Paste after covercress_LCA in system_alkaline.py
# Requires: oil_extraction_sys, covercress_LCA, SAF, protein_isolate,
#           naphtha_product, green_diesel, propane, CFs

PRODUCTS = [SAF, protein_isolate, naphtha_product, green_diesel, propane]
ENERGY_PRODUCTS = [SAF, naphtha_product, green_diesel, propane]  # fuels only
ENERGY_ALL = ENERGY_PRODUCTS + [protein_isolate]

# Market CF for SPI (kg CO2e / kg SPI product)
SPI_CF = 7.0  # same as system_agile_alkaline; or set from literature
protein_isolate.characterization_factors.setdefault('GWP 100yr', SPI_CF)
# If your impact key is already defined as GWP elsewhere, use that same key:
# protein_isolate.characterization_factors[GWP] = SPI_CF

# Digestible-protein replacement ratio vs SPI
PROTEIN_CONTENT_CC = 0.939
PROTEIN_DIGEST_CC = 0.89
# SPI_CONTENT = 0.94
# SPI_DIGEST = 0.95
# RR = (PROTEIN_CONTENT_CC * PROTEIN_DIGEST_CC) / (SPI_CONTENT * SPI_DIGEST)  # ~0.895


def LHV_MJ_h(st):
    if st.F_mass <= 0:
        return 0.0
    return float(st.LHV) / 1000.0  # kJ/h → MJ/h


def energy_allocation_CI(GWP_kg_per_h, products):
    E = {p: LHV_MJ_h(p) for p in products}
    E_tot = sum(E.values())
    if E_tot <= 0 or SAF.F_mass <= 0:
        return float('nan')
    return (GWP_kg_per_h * (E[SAF] / E_tot)) / float(SAF.F_mass)


def protein_SPI_displacement_GWP_h():
    """kg CO2e/h credited: protein isolate displaces SPI (digestibility-adjusted)."""
    CF_protein =  float(protein_isolate.characterization_factors.get(
        'GWP 100yr', SPI_CF
    ))
    return float(protein_isolate.F_mass) * CF_protein


def get_allocation_CIs(lca=None):
    """SAF CIs [kg CO2e/kg] for single-plant system_alkaline."""
    if lca is None:
        lca = covercress_LCA
    oil_extraction_sys.simulate()

    GWP_total_h = float(lca.GWP) * float(SAF.F_mass)  # kg CO2e/h
    m = {p: float(p.F_mass) for p in PRODUCTS}
    m_saf = m[SAF]
    m_all = sum(m.values())

    # Hybrid: SPI displacement credit, then energy among fuels
    GWP_protein_credit_h = protein_SPI_displacement_GWP_h()
    GWP_after_h = GWP_total_h - GWP_protein_credit_h
    CI_hybrid = energy_allocation_CI(GWP_after_h, ENERGY_PRODUCTS)

    # Full displacement: protein + fuel co-products
    fuel_credit_h = sum(
        m[p] * float(p.characterization_factors.get('GWP 100yr', 0.0) or 0.0)
        for p in ENERGY_PRODUCTS[1:]  # naphtha, diesel, propane
    )
    # Ensure fuel CFs exist (match agile defaults if missing)
    defaults = {
        naphtha_product: 3.0,
        green_diesel: 3.21,
        propane: 3.0,
    }
    for st, cf in defaults.items():
        protein_isolate  # noqa — keep lint calm
        st.characterization_factors.setdefault('GWP 100yr', cf)
    fuel_credit_h = sum(m[p] * float(p.characterization_factors['GWP 100yr'])
                        for p in ENERGY_PRODUCTS[1:])
    CI_displacement = (GWP_total_h - GWP_protein_credit_h - fuel_credit_h) / m_saf

    CI_lca = float(lca.GWP)
    CI_energy = energy_allocation_CI(GWP_total_h, ENERGY_ALL)
    CI_energy_fuels = energy_allocation_CI(GWP_total_h, ENERGY_PRODUCTS)
    CI_mass = GWP_total_h / m_all if m_all else float('nan')

    sales = sum(m[p] * float(p.price) for p in PRODUCTS if p.price and m[p] > 0)
    CI_econ = (GWP_total_h / sales) * float(SAF.price) if sales else float('nan')

    LHV_MJ_per_kg = (float(SAF.LHV) / float(SAF.F_mass)) / 1000.0
    to_g_MJ = lambda kg_kg: kg_kg * 1000.0 / LHV_MJ_per_kg

    return {
        'hybrid': CI_hybrid,
        'displacement': CI_displacement,
        'mass': CI_mass,
        'energy': CI_energy,
        'energy_fuels': CI_energy_fuels,
        'economic': CI_econ,
        'lca': CI_lca,
        'GWP_total': GWP_total_h,
        'GWP_protein_credit': GWP_protein_credit_h,
        'm_saf': m_saf,
        'm_all': m_all,
        'sales': sales,
        'to_g_MJ': to_g_MJ,
        
    }


def print_allocation_CIs(lca=None):
    cis = get_allocation_CIs(lca)
    to_g_MJ = cis['to_g_MJ']

    print('\n--- Hybrid credit (protein → SPI) ---')
    print(f'protein isolate : {float(protein_isolate.F_mass):.2f} kg/h')
    # print(f'RR              : {cis["RR"]:.3f}')
    print(f'GWP protein credit : {cis["GWP_protein_credit"]:.1f} kg CO2e/h')
    print(f'GWP total          : {cis["GWP_total"]:.1f} kg CO2e/h')

    print('\n--- Allocation CIs for SAF ---')
    rows = [
        ('LCA (no alloc / EOL)', cis['lca']),
        ('Hybrid (protein→SPI)', cis['hybrid']),
        ('Displacement', cis['displacement']),
        ('Energy (fuels+protein)', cis['energy']),
        ('Energy (fuels only)', cis['energy_fuels']),
        ('Mass', cis['mass']),
        ('Economic', cis['economic']),
    ]
    print(f'{"Method":26s} {"kg/kg":>10s} {"g/MJ":>10s}')
    for name, ci in rows:
        print(f'{name:26s} {ci:10.3f} {to_g_MJ(ci):10.1f}')

    print('\n--- Energy shares (fuels, hybrid basis) ---')
    E = {p.ID: LHV_MJ_h(p) for p in ENERGY_PRODUCTS}
    Et = sum(E.values()) or 1.0
    for ID, e in E.items():
        print(f'  {ID:20s} {e:10.1f} MJ/h  ({100 * e / Et:5.1f}%)')
    return cis


if __name__ == '__main__':
    oil_extraction_sys.simulate()
    print_carbon_and_gwp()
    print_allocation_CIs()