from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import *
from pocket_coffea.parameters.histograms import *
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters import defaults as param_defaults
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.calibrators.common import default_calibrators_sequence
from pocket_coffea.lib.calibrators.common import JetsCalibrator, JetsCalibratorCorrlib, METCalibrator, ElectronsScaleCalibrator

# import workflow
from workflow import ttHbb_Run3Test

# import common_config.common_cuts.dileptonic_presel_functions as presel_cuts
# import common_config.common_cuts.cut_objects as obj_cuts
# import custom_cuts
from common_config.common_cuts.dileptonic_presel_functions import *
from common_config.common_cuts.dileptonic_presel import *
# from CustomWeights import *
from common_config.common_functions.basic_histo_config_DL import basic_DL_histograms
from common_config.common_functions.custom_weights_DL import *
from histConfigBtagEfficiency import btag_sf_hist

import os
config_dir = os.path.dirname(os.path.abspath(__file__))


# Loading default parameters
param_defaults.register_configuration_dir("config_dir", config_dir)
default_parameters = param_defaults.get_default_parameters()
parameters = param_defaults.merge_parameters_from_files(
    default_parameters,
    f"{config_dir}/params/object_preselection_btag_effi.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/hlt_triggers_Run3_DL.yaml",
    # f"{config_dir}/parameters/jets_calibration_Run3_DL.yaml",
    # f"{config_dir}/common_config/common_parameters/dileptonic/lepton_scale_factors_Run3_DL.yaml",
    # f"{config_dir}/common_config/common_parameters/dileptonic/btagging_fixedWP_Run3_DL.yaml",
    update=True)


datasets = {
    "jsons":[
        f"{config_dir}/datasets_2024/files_2024_DL_MC.json"
    ],
    "filter" : {
        "samples": [
            "TTTo2L2Nu",
            "TTBBto2L2Nu",
            # "TTH_Hto2B",
            # "TTToLNu2Q",
            # "TTBBtoLNu2Q",
            # "TWto2L2Nu",
            # "DYJetsToLL",
            # "WtoLNu+jets",
            # "WWto2L2Nu",
            # "WZto3LNu",
            # "WZto2L2Q",
            # "ZZto2L2Nu",
        ],
        "samples_exclude" : [],
        "year": ["2024"]
    },
    "subsamples": {
        'TTTo2L2Nu'  : {
            'ttB' : [get_tt_subProc(ttBid = "ttB")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")],
        },
        # 'TTToLNu2Q'  : {
        #     'ttB' : [get_tt_subProc(ttBid = "ttB")],
        #     'ttC' : [get_tt_subProc(ttBid = "ttC")],
        #     'ttLF' : [get_tt_subProc(ttBid = "ttLF")],
        # },
        # 'TTBBtoLNu2Q'  : {
        #     'ttB' : [get_tt_subProc(ttBid = "ttB")],
        #     'ttC' : [get_tt_subProc(ttBid = "ttC")],
        #     'ttLF' : [get_tt_subProc(ttBid = "ttLF")],
        # },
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
    get_HLTsel(primaryDatasets=[
        "SingleEle", 
        "SingleMuon", 
        "MuonEG", 
        "DoubleEle", 
        "DoubleMuon"])
]


preselections = [get_nObj_min(2, 15., "JetGood"),]


categories = {
    "baseline" : [passthrough],
}

weights_classes = []
weights = {
    "common": {
        "inclusive": [],
    },
}

variations = {
    "weights": {
        "common": {
            "inclusive": [],
        },
    },
    "shape": {
        "common":{
            "inclusive": []
        }
    }
}

variables_btag = {
    "bjets_UParTAK4_L_pt_eta_flav" : btag_sf_hist("BJetGood_UParTAK4_L"),
    "bjets_UParTAK4_M_pt_eta_flav" : btag_sf_hist("BJetGood_UParTAK4_M"),
    "bjets_UParTAK4_T_pt_eta_flav" : btag_sf_hist("BJetGood_UParTAK4_T"),
    "bjets_UParTAK4_XT_pt_eta_flav" : btag_sf_hist("BJetGood_UParTAK4_XT"),
    "bjets_UParTAK4_XXT_pt_eta_flav" : btag_sf_hist("BJetGood_UParTAK4_XXT"),
    "jets_pt_eta_flav" : btag_sf_hist("JetGood")
}

cfg = Configurator(
    parameters = parameters,
    datasets = datasets,
    workflow = ttHbb_Run3Test,
    skim = skim,
    preselections = preselections,
    categories = categories,
    weights_classes = weights_classes,
    weights = weights,
    calibrators = [JetsCalibratorCorrlib],
    variations = variations,
    variables = variables_btag
)

# import cloudpickle
# cloudpickle.register_pickle_by_value(workflow)
# cloudpickle.register_pickle_by_value(presel_cuts)
# cloudpickle.register_pickle_by_value(obj_cuts)
