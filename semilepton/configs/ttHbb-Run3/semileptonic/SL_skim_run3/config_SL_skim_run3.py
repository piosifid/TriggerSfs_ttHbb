from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_eq, get_nObj_min, get_HLTsel, get_nBtag, get_nBtagEq, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap, get_nBtagMin
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.lib.weights.common import weights_run3
from pocket_coffea.lib.weights.common.weights_run3 import SF_ele_trigger

from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor

#import workflow_btag
#from workflow_btag import BTagStudiesProcessor

import custom_cut_functions
import custom_cuts
from custom_cut_functions import *
from custom_cuts import *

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
                                                  update=True)
parameters["run_period"] = "Run3"


cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons":[
	    f"{localdir}/datasets/all_datasets_run3.json",
            f"{localdir}/datasets/signal_MC.json",
		],
        "filter" : {
            "samples": [
                "DATA_EGamma",
		"DATA_SingleMuon",
		"TTH_Hto2B",
		"TTHtoNon2B",
		"TTTo2L2Nu",
                "TTToLNu2Q",
                "SingleTop",
                "WJetsToLNu"
            ],
            "samples_exclude" : [],
            "year": ['2022_preEE','2022_postEE', "2023_preBPix", "2023_postBPix"]

        }
    },

    workflow = ttHbbBaseProcessor,
    
    skim = [get_nPVgood(1),
            eventFlags,
            goldenJson,
            get_nObj_min(3, 15., "Jet"),
            get_nBtagMin(2, 15., "Jet", wp="M"),
            get_HLTsel(primaryDatasets=["SingleEle", "SingleMuon"],),
        ],
    save_skimmed_files = "root://eoscms.cern.ch//eos/cms/store/group/phys_higgs/ttHbb/Run3_semileptonic_skim/",
    
    preselections = [],
    categories = {
    },

    weights_classes = common_weights,
    weights = {
        "common": {
			"inclusive": ["genWeight", "lumi","XS",
                          "pileup",
                          "sf_ele_reco", "sf_ele_id", #"sf_ele_trigger_egm",
                          "sf_mu_id", "sf_mu_iso", #"sf_mu_trigger",
                          ],
            "bycategory" : {}
        },
        "bysample": {
        }
    },

    variations = {
        "weights": {
            "common": {
                "inclusive": ["pileup", 
                              "sf_ele_reco", 
                              "sf_ele_id",
                              #"sf_ele_trigger_egm", 
                              "sf_mu_id", 
                              "sf_mu_iso",
                              #"sf_mu_trigger"
                              ],
                "bycategory" : {}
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
    },
)

import cloudpickle
#cloudpickle.register_pickle_by_value(workflow_btag)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
