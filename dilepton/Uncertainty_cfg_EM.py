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
    "EleMu_pass": [
        custom_get_dilepton(selec="em"),
        get_HLTsel(primaryDatasets=["MuonEG"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "EleMu_fail": [
        custom_get_dilepton(selec="em"),
        get_HLTsel(primaryDatasets=["MET"]),
        get_HLTsel(primaryDatasets=["MuonEG"], invert=True),
    ],

    "EleMu_metHigh_pass": [
        custom_get_dilepton(selec="em"),
        get_MET_min(150),
        get_HLTsel(primaryDatasets=["MuonEG"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "EleMu_metHigh_fail": [
        custom_get_dilepton(selec="em"),
        get_MET_min(150),
        get_HLTsel(primaryDatasets=["MET"]),
        get_HLTsel(primaryDatasets=["MuonEG"], invert=True),
    ],

    "EleMu_metLow_pass": [
        custom_get_dilepton(selec="em"),
        get_MET_less(150),
        get_HLTsel(primaryDatasets=["MuonEG"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "EleMu_metLow_fail": [
        custom_get_dilepton(selec="em"),
        get_MET_less(150),
        get_HLTsel(primaryDatasets=["MET"]),
        get_HLTsel(primaryDatasets=["MuonEG"], invert=True),
    ],

    "EleMu_njetsHigh_pass": [
        custom_get_dilepton(selec="em"),
        get_nJets_min(3),
        get_HLTsel(primaryDatasets=["MuonEG"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "EleMu_njetsHigh_fail": [
        custom_get_dilepton(selec="em"),
        get_nJets_min(3),
        get_HLTsel(primaryDatasets=["MET"]),
        get_HLTsel(primaryDatasets=["MuonEG"], invert=True),
    ],

    "EleMu_njetsLow_pass": [
        custom_get_dilepton(selec="em"),
        get_nJets_less(3),
        get_HLTsel(primaryDatasets=["MuonEG"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "EleMu_njetsLow_fail": [
        custom_get_dilepton(selec="em"),
        get_nJets_less(3),
        get_HLTsel(primaryDatasets=["MET"]),
        get_HLTsel(primaryDatasets=["MuonEG"], invert=True),
    ],

    "EleMu_npvHigh_pass": [
        custom_get_dilepton(selec="em"),
        get_nPVgood(30),
        get_HLTsel(primaryDatasets=["MuonEG"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "EleMu_npvHigh_fail": [
        custom_get_dilepton(selec="em"),
        get_nPVgood(30),
        get_HLTsel(primaryDatasets=["MET"]),
        get_HLTsel(primaryDatasets=["MuonEG"], invert=True),
    ],

    "EleMu_npvLow_pass": [
        custom_get_dilepton(selec="em"),
        get_nPVless(30),
        get_HLTsel(primaryDatasets=["MuonEG"]),
        get_HLTsel(primaryDatasets=["MET"]),
    ],
    "EleMu_npvLow_fail": [
        custom_get_dilepton(selec="em"),
        get_nPVless(30),
        get_HLTsel(primaryDatasets=["MET"]),
        get_HLTsel(primaryDatasets=["MuonEG"], invert=True),
    ],

    "inclusive": [passthrough],
}


year = "2024"
parameters = defaults.merge_parameters_from_files(default_parameters,
                                                  f"{localdir}/params/object_preselection.yaml",
                                                  f"{localdir}/params/triggers.yaml",
                                                  f"{localdir}/params/variations.yaml",
                                                  f"{localdir}/params/plot_options.yaml",
                                                  f"{localdir}/params/jets_calibration_Run3_DL.yaml",
                                                  f"{localdir}/params/lepton_scale_factors_Run3_DL.yaml",
                                               #   f"{localdir}/params/lumi.yaml",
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
			    "DATA_MET"
				
				

		
            ],
            "samples_exclude" : [],
            "year": [year],
           
            # ~ "year": ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']
        },
    

    },
    
    workflow = ttHbb_Run3,
    workflow_options = {
        #"eras": ["A", "B", "C", "D"]
        #"eras": ["B", "C", "D", "E", "F"] #2017
        #"eras": ["B_ver1", "B_ver2", "C", "D", "E", "F"] #2016_preVFP
        #"eras": ["F", "G", "H"] #2016_postVFP},
        # "eras": ["C", "D"] #2022_preEE
        # "eras": ["E", "F", "G" ] #2022_postEE
        # "eras": ["Cv1", "Cv2", "Cv3", "Cv4"] #2023_preBPix
        # "eras": ["D"] #2023_postBPix
         "eras": ["C", "D", "E", "F", "G", "H", "I"] #2024
    }, 

    skim = [ get_nPVgood(1), eventFlags, goldenJson,
             get_HLTsel(primaryDatasets=["MET"])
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
                          "sf_ele_reco",
                          "sf_ele_id","sf_top_pt",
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
        "LeptonGood_pt_1" : HistConf(
            [
                Axis(coll="LeptonGood", field="pt", pos=0, type="variable",
                     bins=[25, 30, 40, 60, 80, 100, 200],
                     label="Leading Lepton $p_{T}$ [GeV]",
                     lim=(25,200))
            ]
        ),
        "LeptonGood_pt_2" : HistConf(
            [
                Axis(coll="LeptonGood", field="pt", pos=1, type="variable",
                     bins=[15, 30, 40, 60, 80, 100, 200],
                     label="Subleading Lepton $p_{T}$ [GeV]",
                     lim=(15,200))
            ]
        ),
        "LeptonGood_eta_1" : HistConf(
            [
                Axis(coll="LeptonGood", field="eta", pos=0, type="variable",
                     bins=[-2.5, -2.0, -1.5660, -1.4442, -1.2, -1.0, -0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4442, 1.5660, 2.0, 2.5],
                     label="Leading Lepton $\eta$",
                     lim=(-2.5,2.5))
            ]
        ),
        "LeptonGood_eta_2" : HistConf(
            [
                Axis(coll="LeptonGood", field="eta", pos=1, type="variable",
                     bins=[-2.5, -2.0, -1.5660, -1.4442, -1.2, -1.0, -0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4442, 1.5660, 2.0, 2.5],
                     label="Subleading Lepton $\eta$",
                     lim=(-2.5,2.5))
            ]
        ),
        **count_hist(name="nJets", coll="JetGood",bins=10, start=0, stop=10),
        "NPV_bin1" : HistConf(
            [
                Axis(coll="PV", field="npvsGood",
                     bins=30, start=0, stop=120,
                     label="$N_{pv}$"),
            ]
        ),
        "NPV_bin2" : HistConf(
            [
                Axis(coll="PV", field="npvsGood",
                     bins=40, start=0, stop=200,
                     label="$N_{pv}$"),
            ]
        ),
        "NPV_bin3" : HistConf(
            [
                Axis(coll="PV", field="npvsGood",
                     bins=40, start=0, stop=180,
                     label="$N_{pv}$"),
            ]
        ),
        "MET" : HistConf(
            [
                Axis(coll="PuppiMET", field="pt", bins=[20, 40, 60, 80, 100, 125, 150, 175, 200], label="$MET$ [GeV]", lim=(20,200))
            ]
        ),
        "lepton_eta_notabs_pt_leading" : HistConf(
            [
                Axis(coll="LeptonGood", field="pt", pos=0, type="variable",
                      bins=[25.0, 50.0, 80.0, 120.0, 200.0 ],
                     label="leading lepton $p_{T}$ [GeV]",
                     lim=(25,200)),
                Axis(coll="LeptonGood", field="eta", pos=0, type="variable",
                     bins=[-2.4, -1.2, 0, 1.2, 2.4 ],
                     label="leading lepton $\eta$",
                     lim=(-2.4,2.4)),
            ]
        ),
        "lepton_eta_pt_leading" : HistConf(
            [
                Axis(coll="LeptonGood", field="pt", pos=0, type="variable",
                     bins=[25.0, 50.0, 80.0, 120.0, 200.0 ],
                     label="leading lepton $p_{T}$ [GeV]",
                     lim=(25,200)),
                Axis(coll="LeptonGood", field="eta", pos=0, type="variable",
                     bins=[ 0, 0.4, 0.9, 1.5, 2.4 ],
                     transform="abs",
                     label="leading lepton $\eta$",
                     lim=(0,2.4)),
            ]
        ),
       "lepton_abseta_pt_subleading" : HistConf(
            [
                Axis(coll="LeptonGood", field="pt", pos=1, type="variable",
                     bins=[15, 50,  80.0, 120.0, 200.0 ],
                     label="subleading lepton $p_{T}$ [GeV]",
                     lim=(15,200)),
                Axis(coll="LeptonGood", field="eta", pos=1, type="variable",
                     bins=[ 0, 0.4, 0.9, 1.5, 2.4 ],
                     transform="abs",
                     label="subleading lepton $\eta$",
                     lim=(0, 2.4)),
            ]
        ),
        "lepton_pt_both_Danyers" : HistConf(
          [
                Axis(name="pt_leading", coll="LeptonGood", field="pt", pos=0, type="variable", scale="log",
                     bins=[25.0, 40.0, 50.0, 60.0, 70.0, 85.0, 110.0, 150.0, 350.0 ],
                     label="leading lepton $p_{T}$ [GeV]",
                     lim=(25,350.0)),
                Axis(name="pt_trailing", coll="LeptonGood", field="pt", pos=1, type="variable", scale="log",
                     bins=[15.0, 20.0, 25.0, 30.0, 35.0, 45.0, 60.0, 90.0, 350.0 ],
                     label="subleading lepton $p_{T}$ [GeV]",
                     lim=(15,350)),
            ]
        ),
       "lepton_pt_both" : HistConf(
          [
                Axis(name="pt_leading", coll="LeptonGood", field="pt", pos=0, type="variable",
                     bins=[25.0, 50.0, 90.0, 200.0 ],
                     label="leading lepton $p_{T}$ [GeV]",
                     lim=(25,200.0)),
                Axis(name="pt_trailing", coll="LeptonGood", field="pt", pos=1, type="variable",
                     bins=[15.0, 50.0, 90.0, 200.0 ],
                     label="subleading lepton $p_{T}$ [GeV]",
                     lim=(15,200.0)),
            ]
        ),
        "lepton_abseta_both" : HistConf(
            [
                Axis(name="eta_leading", coll="LeptonGood", field="eta", pos=0, type="variable",
                     transform="abs",
                     bins=[0, 1.2, 2.4],
                     label="leading lepton $|\\eta|$",
                     lim=(0, 2.4)),
                Axis(name="eta_trailing", coll="LeptonGood", field="eta", pos=1, type="variable",
                     transform="abs",
                     bins=[0, 1.2, 2.4],
                     label="subleading lepton $|\\eta|$",
                     lim=(0, 2.4)),
            ]
        ),
       "lepton_abseta_both_Danyers" : HistConf(
            [
                Axis(name="eta_leading", coll="LeptonGood", field="eta", pos=0, type="variable",
                     transform="abs",
                     bins=[0, 0.2, 0.4, 0.65, 0.9, 1.2, 1.5, 1.9, 2.4],
                     label="leading lepton $|\\eta|$",
                     lim=(0, 2.4)),
                Axis(name="eta_trailing", coll="LeptonGood", field="eta", pos=1, type="variable",
                     transform="abs",
                     bins=[0, 0.2, 0.4, 0.65, 0.9, 1.2, 1.5, 1.9, 2.4],
                     label="subleading lepton $|\\eta|$",
                     lim=(0, 2.4)),
            ]
        ),
        "lepton_abseta_both_test" : HistConf(
            [
                Axis(name="eta_leading", coll="LeptonGood", field="eta", pos=0, type="variable",
                     transform="abs",
                     bins=[0, 1.2, 2.4],
                     label="leading lepton $|\\eta|$",
                     lim=(0, 2.4)),
                Axis(name="eta_trailing", coll="LeptonGood", field="eta", pos=1, type="variable",
                     transform="abs",
                     bins=[-2.4, -1.2, 0, 1.2, 2.4],
                     label="subleading lepton $|\\eta|$",
                     lim=(-2.4, 2.4)),
            ]
        ),
    },
                      
)

import cloudpickle
cloudpickle.register_pickle_by_value(hist_manager)
cloudpickle.register_pickle_by_value(custom_histograms)
cloudpickle.register_pickle_by_value(Base_processor)
cloudpickle.register_pickle_by_value(workflow) # just an example of user defined modules for processors and cuts
cloudpickle.register_pickle_by_value(custom_function)
cloudpickle.register_pickle_by_value(custom_cut)
cloudpickle.register_pickle_by_value(custom_weights_DL)
