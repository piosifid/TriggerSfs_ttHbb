from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import get_nObj_eq, get_nObj_min, get_nObj_less, get_HLTsel, get_nBtagMin, get_nElectron, get_nMuon, get_nPVgood, goldenJson, eventFlags
#from params.custom_histograms import *
import custom_histograms
import hist_manager
from custom_histograms import *
from hist_manager import *
from pocket_coffea.lib.columns_manager import ColOut
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.lib.weights.common import common
import workflow
from workflow import ttHbb_Run2, ttHbb_Run3, semileptonicTriggerProcessor
from math import pi
import Base_processor
import custom_function
import custom_cut
from custom_function import *
from custom_cut import *
import custom_weights_DL
from custom_weights_DL import *
# ~ from params.binning import bins
# ~ from params.axis_settings import axis_settings
import os
localdir = os.path.dirname(os.path.abspath(__file__))
from plot_options import efficiency, scalefactor, ratio, residue
# Loading default parameters
from pocket_coffea.parameters import defaults
default_parameters = defaults.get_default_parameters()
defaults.register_configuration_dir("config_dir", localdir+"/params")

categories_dict = {
    # ---------- DoubleMu ----------
    "DoubleMu_both": [
        custom_get_dilepton(selec="mm"),
        get_HLTsel(primaryDatasets=["DoubleMuon"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "DoubleMu_onlyDL": [
        custom_get_dilepton(selec="mm"),
        get_HLTsel(primaryDatasets=["DoubleMuon"]),
        get_HLTsel(primaryDatasets=["MET"], invert=True),
    ],
    "DoubleMu_onlyMET": [
        custom_get_dilepton(selec="mm"),
        get_HLTsel(primaryDatasets=["DoubleMuon"], invert=True),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "DoubleMu_neither": [
        custom_get_dilepton(selec="mm"),
        get_HLTsel(primaryDatasets=["DoubleMuon"], invert=True),
        get_HLTsel(primaryDatasets=["MET"], invert=True),
    ],
    "DoubleMu_all": [
        custom_get_dilepton(selec="mm"),
    ],

    # ---------- DoubleEle ----------
    "DoubleEle_both": [
        custom_get_dilepton(selec="ee"),
        get_HLTsel(primaryDatasets=["DoubleEle"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "DoubleEle_onlyDL": [
        custom_get_dilepton(selec="ee"),
        get_HLTsel(primaryDatasets=["DoubleEle"]),
        get_HLTsel(primaryDatasets=["MET"], invert=True),
    ],
    "DoubleEle_onlyMET": [
        custom_get_dilepton(selec="ee"),
        get_HLTsel(primaryDatasets=["DoubleEle"], invert=True),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "DoubleEle_neither": [
        custom_get_dilepton(selec="ee"),
        get_HLTsel(primaryDatasets=["DoubleEle"], invert=True),
        get_HLTsel(primaryDatasets=["MET"], invert=True),
    ],
    "DoubleEle_all": [
        custom_get_dilepton(selec="ee"),
    ],

    # ---------- EleMu ----------
    "EleMu_both": [
        custom_get_dilepton(selec="em"),
        get_HLTsel(primaryDatasets=["MuonEG"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "EleMu_onlyDL": [
        custom_get_dilepton(selec="em"),
        get_HLTsel(primaryDatasets=["MuonEG"]),
        get_HLTsel(primaryDatasets=["MET"], invert=True),
    ],
    "EleMu_onlyMET": [
        custom_get_dilepton(selec="em"),
        get_HLTsel(primaryDatasets=["MuonEG"], invert=True),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "EleMu_neither": [
        custom_get_dilepton(selec="em"),
        get_HLTsel(primaryDatasets=["MuonEG"], invert=True),
        get_HLTsel(primaryDatasets=["MET"], invert=True),
    ],
    "EleMu_all": [
        custom_get_dilepton(selec="em"),
    ],

    # ---------- Inclusive ----------
    "inclusive": [passthrough],
}

year = "2024"
parameters = defaults.merge_parameters_from_files(default_parameters,
                                                  f"{localdir}/params/object_preselection.yaml",
                                                  f"{localdir}/params/triggers.yaml",
                                                  f"{localdir}/params/variations.yaml",
                                                  f"{localdir}/params/plot_options.yaml",
                                                 # f"{localdir}/params/lumi.yaml",
                                                  update=True)
parameters["run_period"] = "Run3"

cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons":[
			f"{localdir}/datasets/DATA_MET_2024.json",
			f"{localdir}/datasets/Run3_MC_2024_Ttbar.json",
            #f"{localdir}/datasets/backgrounds_MC_ttbar_SL.json"
			
		],
        
        "filter" : {
            "samples": [
				"TTTo2L2Nu",
                "TTToLNu2Q",
			    #"DATA_MET"
				
				

		
            ],
            "samples_exclude" : [],
            "year": [year],
           
            # ~ "year": ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']
        },
    

    },
    
    
    workflow = ttHbb_Run3,
    workflow_options = {
       # "eras": ["A", "B", "C", "D"]
        #"eras": ["B", "C", "D", "E", "F"] #2017
        #"eras": ["B_ver1", "B_ver2", "C", "D", "E", "F"] #2016_preVFP
        #"eras": ["F", "G", "H"] #2016_postVFP},
        # "eras": ["C", "D"] #2022_preEE
       #  "eras": ["E", "F", "G" ] #2022_postEE
       #  "eras": ["Cv1", "Cv2", "Cv3", "Cv4"] #2023_preBPix
        # "eras": ["D"] #2023_postBPix
        "eras": ["C", "D", "E", "F", "G", "H", "I"] #2024
    }, 

    skim = [ get_nPVgood(1), eventFlags, goldenJson,
             ],
             
    preselections = [dileptonic_presel],
    
    categories = {
        **categories_dict         
    },


       weights_classes = common.common_weights + [SF_btag_fixed_wp, SF_top_pt],
       weights = {
        "common": {
            "inclusive": [ 
                          "genWeight",
                          "lumi",
                          "XS",
                          "pileup",
                          "sf_ele_reco","sf_top_pt",
                          "sf_ele_id",
                          "sf_mu_id",
                          "sf_mu_iso",# "sf_mu_trigger"
                          ],
            "bycategory" : {
            }
        },
        "bysample": {
        }
    },

    variations = {
        "weights": {
            "common": {
                "inclusive": [ ],
                "bycategory" : {
                }
            },
            "bysample": {
            }
        },
        "shape": {
            "common":{
                "inclusive": [  ]
            }
        }
    },
    
variables = {
        **count_hist(name="nLeptons", coll="LeptonGood",bins=3, start=0, stop=5),
    },
                      
)

import cloudpickle
cloudpickle.register_pickle_by_value(hist_manager)
cloudpickle.register_pickle_by_value(custom_histograms)
cloudpickle.register_pickle_by_value(Base_processor)
cloudpickle.register_pickle_by_value(workflow) 
cloudpickle.register_pickle_by_value(custom_function)
cloudpickle.register_pickle_by_value(custom_cut)
cloudpickle.register_pickle_by_value(custom_weights_DL)
