from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_eq, get_nObj_min, get_HLTsel, get_nBtag, get_nBtagEq, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.lib.weights.common import weights_run3
from pocket_coffea.lib.weights.common.weights_run3 import SF_ele_trigger

from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor

import workflow_btagSF
from workflow_btagSF import btagSFfixedWP

import custom_cut_functions
import custom_cuts
from custom_cut_functions import *
from custom_cuts import *
import CustomWeights
from CustomWeights import *
from histConfigBtagEfficiency import btag_sf_hist

import os
localdir = os.path.dirname(os.path.abspath(__file__))

# Loading default parameters
from pocket_coffea.parameters import defaults
default_parameters = defaults.get_default_parameters()
defaults.register_configuration_dir("config_dir", localdir+"/params")


parameters = defaults.merge_parameters_from_files(default_parameters,
                                                  f"{localdir}/params/object_preselection_SL.yaml",
                                                  f"{localdir}/params/triggers_SL.yaml",
                                                  f"{localdir}/params/btagging.yaml",
                                                  f"{localdir}/params/lepton_scale_factors.yaml",
                                                  f"{localdir}/params/plotting_style.yaml",
                                                  f"{localdir}/params/jets_calibration.yaml",
                                                  update=True)
parameters["run_period"] = "Run3"

cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons":[
            f"{localdir}/datasets/signal_MC.json",
            f"{localdir}/datasets/background_MC.json",
            f"{localdir}/datasets/minor_background_MC.json",
			
		],
        "filter" : {
            "samples": [
				"TTH_Hto2B",
				"TTHtoNon2B",
				"TTTo2L2Nu",
                "TTToLNu2Q",
                "TWminus",
                "TWplus",
                "WJetsToLNu",
                "ZZ",
                "WW",
                "WZ",
                #"TTLL_ML_to50",
                #"TTLL_ML_50",
                #"TTNuNu",
                #"TTLNu",
                #"TTZ",
                "DYJetsToLL", 
				],
            "samples_exclude" : [],
            "year": ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']

        },
        "subsamples": {
        }
    },

    workflow = btagSFfixedWP,
    
    skim = [get_nPVgood(1),
            eventFlags,
            goldenJson,
            get_nObj_min(3, 15., "Jet"),
            get_HLTsel(primaryDatasets=["SingleEle", "SingleMuon"],),
        ],

    preselections = [semileptonic_presel_nobtag], # >=3j, >=0b
    categories = {
        "baseline": [passthrough]
    },

    weights_classes = common_weights + [SF_ele_trigger,SF_top_pt],
    weights = {
        "common": {
			"inclusive": ["genWeight", "lumi","XS",
                          "pileup"
                          ],
            "bycategory" : { }
        },
        "bysample": {
            "TTTo2L2Nu": {
                "inclusive": ["sf_top_pt"],
            },
            "TTToLNu2Q": {
                "inclusive": ["sf_top_pt"],
            }
        }
    },

    variations = {
        "weights": {
            "common": {
                "inclusive": ["pileup",
                              ],
                "bycategory" : { } 
            },
            "bysample": {
            }
        },
        "shape": {
            "common":{
                "inclusive": []
            }
        }
    },
    
    variables = {
        **count_hist(name="nJets", coll="JetGood",bins=10, start=2, stop=12),
        **count_hist(name="nLeptons", coll="LeptonGood",bins=3, start=0, stop=3),
        **lepton_hists(coll="LeptonGood",pos=0),
        **lepton_hists(coll="ElectronGood",pos=0),
        **lepton_hists(coll="MuonGood",pos=0),
        **jet_hists(name="jet", coll="JetGood", pos=0),
        **jet_hists(name="jet", coll="JetGood", pos=1),
        **jet_hists(name="jet", coll="JetGood", pos=2),
        **jet_hists(name="jet", coll="JetGood", pos=3),
        **jet_hists(name="jet", coll="JetGood", pos=4),
        
        "bjets_deepJet_L_pt_eta_flav" : btag_sf_hist("BJetGood_deepJet_L"),
        "bjets_deepJet_M_pt_eta_flav" : btag_sf_hist("BJetGood_deepJet_M"),
        "bjets_deepJet_T_pt_eta_flav" : btag_sf_hist("BJetGood_deepJet_T"),
        "bjets_deepJet_XT_pt_eta_flav" : btag_sf_hist("BJetGood_deepJet_XT"),
        "bjets_deepJet_XXT_pt_eta_flav" : btag_sf_hist("BJetGood_deepJet_XXT"),
        
        "bjets_particleNet_L_pt_eta_flav" : btag_sf_hist("BJetGood_particleNet_L"),
        "bjets_particleNet_M_pt_eta_flav" : btag_sf_hist("BJetGood_particleNet_M"),
        "bjets_particleNet_T_pt_eta_flav" : btag_sf_hist("BJetGood_particleNet_T"),
        "bjets_particleNet_XT_pt_eta_flav" : btag_sf_hist("BJetGood_particleNet_XT"),
        "bjets_particleNet_XXT_pt_eta_flav" : btag_sf_hist("BJetGood_particleNet_XXT"),
        
        "bjets_robustParticleTransformer_L_pt_eta_flav" : btag_sf_hist("BJetGood_robustParticleTransformer_L"),
        "bjets_robustParticleTransformer_M_pt_eta_flav" : btag_sf_hist("BJetGood_robustParticleTransformer_M"),
        "bjets_robustParticleTransformer_T_pt_eta_flav" : btag_sf_hist("BJetGood_robustParticleTransformer_T"),
        "bjets_robustParticleTransformer_XT_pt_eta_flav" : btag_sf_hist("BJetGood_robustParticleTransformer_XT"),
        "bjets_robustParticleTransformer_XXT_pt_eta_flav" : btag_sf_hist("BJetGood_robustParticleTransformer_XXT"),
        
        "jets_pt_eta_flav" : btag_sf_hist("JetGood")
    },
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow_btagSF)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
cloudpickle.register_pickle_by_value(CustomWeights)
