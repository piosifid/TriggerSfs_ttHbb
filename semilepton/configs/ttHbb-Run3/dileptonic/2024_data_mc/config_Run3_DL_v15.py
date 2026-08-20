from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import *
from pocket_coffea.parameters.histograms import *
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters import defaults as param_defaults
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.calibrators.common import default_calibrators_sequence
from pocket_coffea.lib.calibrators.common import JetsCalibrator, JetsCalibratorCorrlib, METCalibrator, ElectronsScaleCalibrator

# import workflow
from workflow import ttHbb_Run3_DL

# import common_config.common_cuts.dileptonic_presel_functions as presel_cuts
# import common_config.common_cuts.cut_objects as obj_cuts
# import custom_cuts
from common_config.common_cuts.dileptonic_presel_functions import *
from common_config.common_cuts.dileptonic_presel import *
# from CustomWeights import *
from common_config.common_functions.basic_histo_config_DL import basic_DL_histograms
from common_config.common_functions.custom_weights_DL import *
from common_config.common_functions.custom_btag_fixeWP_kinfit import *

import os
config_dir = os.path.dirname(os.path.abspath(__file__))


# Loading default parameters
param_defaults.register_configuration_dir("config_dir", config_dir)
default_parameters = param_defaults.get_default_parameters()
parameters = param_defaults.merge_parameters_from_files(
    default_parameters,
    f"{config_dir}/common_config/common_parameters/dileptonic/object_preselection_DL_Run3.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/hlt_triggers_Run3_DL.yaml",
    # f"{config_dir}/common_config/common_parameters/dileptonic/jets_calibration_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/lepton_scale_factors_Run3_DL.yaml",
    # f"{config_dir}/common_config/common_parameters/dileptonic/btagging_fixedWP_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/btagging_fixedWP_Run3_DL_ttsplit.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/pileup_2024.yaml",
    update=True)


datasets = {
    "jsons":[
        f"{config_dir}/common_config/common_datasets/files_skim_24_DL.json"
    ],
    "filter" : {
        "samples": [
            # "DATA_EGamma",
            # "DATA_Muon",
            # "DATA_MuonEG",
            "TTToLNu2Q",
            # "TTTo2L2Nu",
            # "TTBBtoLNu2Q",
            # "TTBBto2L2Nu",
            # "TTH_Hto2B",
            # "TWto2L2Nu",
            # "WWto2L2Nu",
            # "WZto3LNu",
            # "WZto2L2Q",
            # "ZZto2L2Nu",
            # "DYJetsToLL",
            # "WtoLNu+jets"
        ],
        "samples_exclude" : [],
        "year": ["2024"]
        # "year": ["2022_postEE"]
        # "year": ['2022_preEE','2023_preBPix','2023_postBPix']
    },
    "subsamples": {
        'DATA_MuonEG'  : {'rmOverlap' : [
            get_HLTsel(primaryDatasets=["MuonEG"])] 
        },
        'DATA_Muon'  : {'rmOverlap' : [
            get_HLTsel(primaryDatasets=["DoubleMuon", "SingleMuon"]), 
            get_HLTsel(primaryDatasets=["MuonEG"], invert=True)] 
        },
        'DATA_EGamma'  : {'rmOverlap' : [
            get_HLTsel(primaryDatasets=["DoubleEle", "SingleEle"]), 
            get_HLTsel(primaryDatasets=["MuonEG", "DoubleMuon", "SingleMuon"], invert=True)] 
        },
        #subdivide tt sample according to additional jets
        'TTTo2L2Nu'  : {
            'ttB' : [get_tt_subProc(ttBid = "ttB")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")],
        },
        'TTToLNu2Q'  : {
            'ttB' : [get_tt_subProc(ttBid = "ttB")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")],
        },
        'TTBBtoLNu2Q'  : {
            'ttB' : [get_tt_subProc(ttBid = "ttB")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")],
        },
        'TTBBto2L2Nu'  : {
            'ttB' : [get_tt_subProc(ttBid = "ttB")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")],
        }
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


preselections = [dileptonic_presel_standard()]


categories = {
    "baseline_all" : [passthrough],
    "baseline_ee" : [custom_get_dilepton(selec = "ee")],
    "baseline_em" : [custom_get_dilepton(selec = "em")],
    "baseline_mm" : [custom_get_dilepton(selec = "mm")],
    "3j3b_all": [get_nBtagMin(3)],
    "3j3b_ee": [get_nBtagMin(3), custom_get_dilepton(selec = "ee")],
    "3j3b_em": [get_nBtagMin(3), custom_get_dilepton(selec = "em")],
    "3j3b_mm": [get_nBtagMin(3), custom_get_dilepton(selec = "mm")],

    "baseline_all_DYcuts" : [dileptonic_presel_DYcuts()],
    "3j3b_all_DYcuts" : [dileptonic_presel_DYcuts(), get_nBtagMin(3)],
}

weights_classes = common.common_weights + [SF_btag_fixed_wp_kinfit, SF_top_pt, SF_trigger_DL]
weights = {
    "common": {
        "inclusive": [
            # "sf_trigger_DL",
            "sf_btag_fixed_wp_kinfit",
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
        "TTTo2L2Nu": {
            "inclusive": ["sf_top_pt"],
        },
        "TTToLNu2Q": {
            "inclusive": ["sf_top_pt"],
        },
        "TTBBto2L2Nu": {
            "inclusive": ["sf_top_pt"],
        },
        "TTBBtoLNu2Q": {
            "inclusive": ["sf_top_pt"],
        }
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
                "sf_btag_fixed_wp_kinfit"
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
            "inclusive": [
                "jet_calibration_corrlib"
            ]
        }
    }
}


cfg = Configurator(
    parameters = parameters,
    datasets = datasets,
    workflow = ttHbb_Run3_DL,
    skim = skim,
    preselections = preselections,
    categories = categories,
    weights_classes = weights_classes,
    weights = weights,
    # calibrators = [JetsCalibratorCorrlib, METCalibrator],
    # calibrators = [JetsCalibrator, METCalibrator, ElectronsScaleCalibrator],
    calibrators = [JetsCalibratorCorrlib, METCalibrator, ElectronsScaleCalibrator],
    variations = variations,
    variables = basic_DL_histograms
)

# import cloudpickle
# cloudpickle.register_pickle_by_value(workflow)
# cloudpickle.register_pickle_by_value(presel_cuts)
# cloudpickle.register_pickle_by_value(obj_cuts)
