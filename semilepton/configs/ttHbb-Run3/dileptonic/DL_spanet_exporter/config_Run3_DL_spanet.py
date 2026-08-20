from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import *
from pocket_coffea.parameters.histograms import *
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters import defaults as param_defaults
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.columns_manager import ColOut


import workflow_spanet
from workflow_spanet import ttHbb_DL_spanet

from common_config.common_cuts.dileptonic_presel_functions import *
from common_config.common_cuts.dileptonic_presel import *
# from CustomWeights import *
from common_config.common_functions.basic_histo_config_DL import basic_DL_histograms
from common_config.common_functions.custom_weights_DL import *

import os
config_dir = os.path.dirname(os.path.abspath(__file__))


# Loading default parameters
param_defaults.register_configuration_dir("config_dir", config_dir)
default_parameters = param_defaults.get_default_parameters()
parameters = param_defaults.merge_parameters_from_files(
    default_parameters,
    f"{config_dir}/parameters/object_preselection_DL_Run3_spanet.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/hlt_triggers_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/jets_calibration_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/lepton_scale_factors_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/btagging_fixedWP_Run3_DL.yaml",
    update=True)


datasets = {
    "jsons":[
        # f"{dataset_dir}/skimmed_dataset_def_TEST.json"
        f"{config_dir}/common_config/common_datasets/files_skim_22postEE_DL_RWTH.json"
    ],
    "filter" : {
        "samples": [
            # "TTTo2L2Nu",
            # "TTH_Hto2B",
            # "TTH_Hto2B_v2",
            "TTToLNu2Q",
            "TWto2L2Nu",
            "TTZ-ZtoQQ",
            # "TTHtoNon2B",
        ],
        "samples_exclude" : [],
        # "year": ["2022_postEE"]
        # "year": ['2023_preBPix','2023_postBPix']
        "year": ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']
    },
    "subsamples": {

        # 'TTTo2L2Nu'  : {
        #     'ttb' : [get_tt_subProc(ttBid = "ttb")],
        #     'tt2b' : [get_tt_subProc(ttBid = "tt2b")],
        #     'ttbb' : [get_tt_subProc(ttBid = "ttbb")],
        #     'ttC' : [get_tt_subProc(ttBid = "ttC")],
        #     'ttLF' : [get_tt_subProc(ttBid = "ttLF")]
        # },
    }
}

skim = [
]


preselections = [dileptonic_presel_spanet]


categories = {
    "baseline_all" : [passthrough],
}

weights_classes = common.common_weights
weights = {
    "common": {
        "inclusive": [
            ],
        "bycategory" : {}
    },
    "bysample": {
    }
}

variations = {
    "weights": {
        "common": {
            "inclusive": [
                ],
            "bycategory" : {
            }
        },
    },
    "shape": {
        "common":{
            "inclusive": []
        }
    }
}

columns = {
    "common": {
        "inclusive": [
            ColOut("LeptonGood", ["pt", "eta", "phi", "sin_phi", "cos_phi", "isElectron"]),
            ColOut("PuppiMET", ["pt", "phi", "sin_phi", "cos_phi"]),
            # ColOut("LHENeutrino", ["pt", "eta", "phi", "sin_phi", "cos_phi"]),
            ColOut(
                "JetGood",
                [
                    "pt", "eta", "phi", "sin_phi", "cos_phi",
                    "btagRobustParTAK4B", "btag_L", "btag_M", "btag_T", "btag_XT", "btag_XXT",
                    "mass"
                    # Jet_PNetRegPtRawCorr*Jet_PNetRegPtRawCorrNeutrino, 
                ]
            ),
            ColOut("Event", ["HT"]),
            ColOut(
                "SPANetIdc",
                [                
                    "Idx_X_b1",
                    "Idx_X_b2",
                    "Idx_t_b",
                    "Idx_t_lep",
                    "Idx_at_b",
                    "Idx_at_lep"
                ]
            )
        ],
        "bycategory": {}
    },
    "bysample": {}
}


cfg = Configurator(
    parameters = parameters,
    datasets = datasets,
    workflow = ttHbb_DL_spanet,
    # ~ workflow_options = {"parton_jet_min_dR": 0.3},
    skim = skim,
    preselections = preselections,
    categories = categories,
    weights_classes = weights_classes,
    weights = weights,
    variations = variations,
    variables = basic_DL_histograms,
    columns = columns
)

# import cloudpickle
# cloudpickle.register_pickle_by_value(workflow_spanet)
# cloudpickle.register_pickle_by_value(custom_cut_functions)
# cloudpickle.register_pickle_by_value(custom_cuts)