from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import *
from pocket_coffea.parameters.histograms import *
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters import defaults as param_defaults
from pocket_coffea.lib.weights.common import common

# import workflow
# from workflow import ttHbb_Run3Test
# import workflow_SvsB
from workflow_SvsB import ttHbb_Run3_SvsB

# import custom_cut_functions
# import custom_cuts
from custom_cut_functions import *
from custom_cuts import *
from CustomWeights import *
from variables_SvsB import variables_histos

import os
config_dir = os.path.dirname(os.path.abspath(__file__))


# Loading default parameters
param_defaults.register_configuration_dir("config_dir", config_dir)
default_parameters = param_defaults.get_default_parameters()
parameters = param_defaults.merge_parameters_from_files(
    default_parameters,
    f"{config_dir}/common_config/common_parameters/dileptonic/object_preselection_DL_Run3.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/hlt_triggers_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/jets_calibration_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/lepton_scale_factors_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/btagging_fixedWP_Run3_DL.yaml",
    update=True)


datasets = {
    "jsons":[
        f"{config_dir}/common_config/common_datasets/dataset_definition_skim_hadd_Run3_DL.json"
    ],
    "filter" : {
        "samples": [
            # "DATA_EGamma",
            # "DATA_DoubleMuon",
            # "DATA_MuonEG",
            "TTTo2L2Nu",
            "TTH_Hto2B",
            "TTToLNu2Q",
            "TWto2L2Nu",
            # "TTLL",
            # "TTNuNu",
            # "TTLNu",
            "TTZ-ZtoQQ",
            # "TTHtoNon2B",
            # "DYJetsToLL",
            # "WtoLNu+jets",
            ## "WWto2L2Nu",
            ## "WZto3LNu",
            ## "ZZto2L2Nu",
        ],
        "samples_exclude" : [],
        # "year": ["2022_postEE"]
        "year": ['2022_preEE', '2022_postEE','2023_preBPix','2023_postBPix']
    },
    "subsamples": {
        # subdivide tt sample according to additional jets
        'TTTo2L2Nu'  : {
            'ttb' : [get_tt_subProc(ttBid = "ttb")],
            'tt2b' : [get_tt_subProc(ttBid = "tt2b")],
            'ttbb' : [get_tt_subProc(ttBid = "ttbb")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")]
        },
    #     'TTToLNu2Q'  : {
    #         'ttb' : [get_tt_subProc(ttBid = "ttb")],
    #         'tt2b' : [get_tt_subProc(ttBid = "tt2b")],
    #         'ttbb' : [get_tt_subProc(ttBid = "ttbb")],
    #         'ttC' : [get_tt_subProc(ttBid = "ttC")],
    #         'ttLF' : [get_tt_subProc(ttBid = "ttLF")]
    #     }
    }
}

skim = [
    get_nPVgood(1), 
    eventFlags, 
    goldenJson,
    get_nObj_min(2, 15., "Jet"),
    get_nBtagMin(1, coll="Jet", wp="M"),
    get_nLep_min(2),
    get_HLTsel(primaryDatasets=[
        "SingleEle", 
        "SingleMuon", 
        "MuonEG", 
        "DoubleEle", 
        "DoubleMuon"])
]


preselections = [dileptonic_presel_3j1b]


categories = {
    "baseline_all" : [passthrough],
    "3j3b_all" : [get_nBtagMin(3)],
    "SR" : [get_cat_by_max_score("Signal")],
    "CR" : [get_cat_by_max_score("Background")],
    # "CR_ttbb" : [get_cat_by_max_score("ttbb")],
    # "CR_ttb" : [get_cat_by_max_score("ttb")],
    # "CR_tt2b" : [get_cat_by_max_score("tt2b")],
    # "CR_ttC" : [get_cat_by_max_score("ttC")],
    # "CR_ttLF" : [get_cat_by_max_score("ttLF")],
}

weights_classes = common.common_weights + [SF_btag_fixed_wp, SF_top_pt, SF_trigger_DL]
weights = {
    "common": {
        "inclusive": [
            # "sf_trigger_DL",
            # "sf_btag_fixed_wp",
            "genWeight",
            "lumi",
            "XS",
            "pileup",
            "sf_ele_reco",
            "sf_ele_id",
            "sf_mu_id",
            "sf_mu_iso", 
            # "sf_ele_trigger",
            # "sf_mu_trigger",
            # "sf_btag", 
            # "sf_btag_calib",
            # "sf_jet_puId"
            ],
        "bycategory" : {}
    },
    "bysample": {
        # "TTTo2L2Nu": {
        #     "inclusive": ["sf_top_pt"],
        # },
        # "TTToLNu2Q": {
        #     "inclusive": ["sf_top_pt"],
        # }
    }
}

variations = {
    "weights": {
        "common": {
            "inclusive": [
                "pileup", 
                "sf_ele_reco", 
                "sf_ele_id", 
                "sf_mu_id", 
                "sf_mu_iso", 
                # "sf_btag_fixed_wp"
                ],
            "bycategory" : {
            }
        },
        # "bysample": {
        #     "TTTo2L2Nu": {
        #         "inclusive": ["sf_top_pt"],
        #     },
        #     "TTToLNu2Q": {
        #         "inclusive": ["sf_top_pt"],
        #     }
        # }
    },
    "shape": {
        "common":{
            "inclusive": []
        }
    }
}

spanetdir = "/home/home4/institut_1b/nattland/ttHbb_analysis/spanet/trained_models/"

cfg = Configurator(
    parameters = parameters,
    datasets = datasets,
    workflow = ttHbb_Run3_SvsB,    
    workflow_options = {
        "onnx_file": f"{spanetdir}spanet_model_SvsB_balanced/spanet_LMT_SvB_balanced.onnx",
        "event_file": f"{spanetdir}spanet_model_SvsB_balanced/event.yaml"
        # "onnx_file": f"{spanetdir}/spanet_model_KAI/spanet_kai_v2_log.onnx",
        # "event_file": f"{spanetdir}/spanet_model_KAI/event.yaml"
    },
    skim = skim,
    preselections = preselections,
    categories = categories,
    weights_classes = weights_classes,
    weights = weights,
    variations = variations,
    variables = variables_histos
)

# import cloudpickle
# cloudpickle.register_pickle_by_value(workflow_spanetEval)
# cloudpickle.register_pickle_by_value(custom_cut_functions)
# cloudpickle.register_pickle_by_value(custom_cuts)