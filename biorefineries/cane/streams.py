# -*- coding: utf-8 -*-
"""
"""
from biosteam import stream_kwargs
from biorefineries.cellulosic.streams import *
from biorefineries.ethanol.streams import *
from biorefineries.biodiesel.streams import *

bagasse = stream_kwargs('bagasse')
bagasse_pellets = stream_kwargs('bagasse_pellets')
filter_cake = stream_kwargs('filter_cake')
sugarcane = stream_kwargs('sugarcane',
    Water=0.7,
    Glucose=0.01208,
    Sucrose=0.1369,
    Ash=0.006,
    Cellulose=0.06115,
    Hemicellulose=0.03608,
    Lignin=0.03276,
    Solids=0.015,
    total_flow=333334.2,
    units='kg/hr',
    price=0.03455
)
lipidcane = stream_kwargs('lipidcane',
    Ash=2000.042,
    Cellulose=26986.69,
    Glucose=2007.067,
    Hemicellulose=15922.734,
    Lignin=14459.241,
    TAG=10035.334,
    Solids=5017.667,
    Sucrose=22746.761,
    Water=234157.798,
    units='kg/hr',
    price=0.03455,
)
oilcane = lipidcane.copy()
oilcane['ID'] = 'oilcane'
TAG = oilcane['TAG']
oilcane['TAG'] = 0.80 * TAG
oilcane['PL'] = 0.10 * TAG
oilcane['FFA'] = 0.10 * TAG
cane = oilcane.copy() # Default cane feedstock (oilcane composition)
cane['ID'] = 'cane'
condensate = stream_kwargs('condensate')
bagasse_to_boiler = stream_kwargs('bagasse_to_boiler')
shredded_cane = stream_kwargs('shredded_cane')
untreated_juice = stream_kwargs('untreated_juice')
H3PO4 = stream_kwargs('H3PO4',
    H3PO4=74.23,
    Water=13.1,
    units='kg/hr',
    price=0
)
lime = stream_kwargs('lime',
    CaO=333.0,
    Water=2200.0,
    units='kg/hr',
    price=0.077
)
polymer = stream_kwargs('polymer',
    Flocculant=0.83,
    units='kg/hr',
    price=0
)
clarified_juice = stream_kwargs('clarified_juice')
screened_juice = stream_kwargs('screened_juice', 
    Glucose=3802,
    Sucrose=4.309e+04,
    Water=2.59e+05,
    H3PO4=83.33,
    units='kg/hr',
    T=372
)
stillage = stream_kwargs('stillage')
fiber_fines = stream_kwargs('fiber_fines')
evaporator_condensate = stream_kwargs('evaporator_condensate')
vent = stream_kwargs('vent')
vinasse = stream_kwargs('vinasse')
wastewater = stream_kwargs('wastewater')
emissions = stream_kwargs('emissions')
ash_disposal = stream_kwargs('ash_disposal')
molasses = stream_kwargs('molasses')
lipid = stream_kwargs('lipid')
cellmass = stream_kwargs('cellmass')
fermentation_effluent = stream_kwargs('fermentation_effluent')
spent_oil_wash_water = stream_kwargs('spent_oil_wash_water')
sugar = stream_kwargs('sugar', price=0.419) # https://markets.businessinsider.com/commodities/sugar-price?op=1 (3/18/2022)
acTAG = stream_kwargs('acTAG', price=1.633) 
crude_oil = stream_kwargs('crude_oil', price=0.661) # 30 cts / lb (vegetable); 5yr average https://www.ams.usda.gov/mnreports/lswagenergy.pdf

# %% Default inlets for system factories that start mid-process
# (compositions from simulating the default upstream system)

bagasse_feed = stream_kwargs(
    'bagasse',
    Water=51240.0,
    Glucose=182.0,
    Sucrose=2063.0,
    Ash=1941.0,
    Cellulose=19780.0,
    Hemicellulose=11670.0,
    Lignin=10600.0,
    Solids=5000.0,
    units='kg/hr',
    T=304.19,
)
molasses_feed = stream_kwargs(
    'molasses',
    Water=2080.0,
    Glucose=203.7,
    Sucrose=2309.0,
    H3PO4=2347.0,
    Flocculant=0.83,
    CaO=417.3,
    units='kg/hr',
    T=318.15,
)
fermentation_effluent_feed = stream_kwargs(
    'fermentation_effluent',
    Water=60450.0,
    Glucose=14.08,
    H3PO4=31.84,
    Yeast=5249.0,
    Glycerol=19.19,
    PL=100.3,
    FFA=265.2,
    DAG=11.25,
    TAG=5992.0,
    units='kg/hr',
    T=305.15,
)
stillage_feed = stream_kwargs(
    'stillage',
    Water=79270.0,
    Ethanol=0.7927,
    Glucose=727.8,
    H3PO4=31.84,
    Yeast=20.67,
    PL=100.3,
    FFA=265.2,
    DAG=11.25,
    TAG=601.5,
    units='kg/hr',
    T=309.12,
)
acTAG_lipid_feed = stream_kwargs(
    'lipid',
    Water=0.007534,
    PL=76.96,
    FFA=318.0,
    DAG=16.44,
    TAG=879.1,
    AcTAG=1769.0,
    units='kg/hr',
    T=357.15,
)
