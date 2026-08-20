from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import *
from pocket_coffea.parameters.histograms import *
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters import defaults as param_defaults
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.columns_manager import ColOut

# import workflow_assign_export
from workflow_assign_export import ttHbb_DL_assign_export

# import common_config.common_cuts.dileptonic_presel_functions as presel_cuts
# import common_config.common_cuts.cut_objects as obj_cuts
# import custom_cuts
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
    f"{config_dir}/common_config/common_parameters/dileptonic/hlt_triggers_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/lepton_scale_factors_Run3_DL.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/object_preselection_DL_Run2.yaml",
    update=True)


datasets = {
    "jsons":[
        f"{config_dir}/common_config/common_datasets/samples_skim_UL2018_DL_RWTH.json",
    ],
    "filter" : {
        # "samples": ttH_sample_list+[
        #     "TTbb_4f_TTTo2L2Nu",
        # ],
        # "samples": [
        #     "MC_ttHToBB_M-65",
        # ],
        "samples": [
            "ttHTobb",
            "TTbb_4f_TTTo2L2Nu",
            "TTbb_4f_TTToSemiLeptonic",
            "TTTo2L2Nu",
            "TTToSemiLeptonic",
            "SingleTop",
            "DYJets",
        ],
        "samples_exclude" : [],
        "year": ["2018"]
    },
    "subsamples": {
        'TTbb_4f_TTTo2L2Nu'  : {
            'ttb' : [get_tt_subProc(ttBid = "ttb")],
            'tt2b' : [get_tt_subProc(ttBid = "tt2b")],
            'ttbb' : [get_tt_subProc(ttBid = "ttbb")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")]
        },
        'TTbb_4f_TTToSemiLeptonic'  : {
            'ttb' : [get_tt_subProc(ttBid = "ttb")],
            'tt2b' : [get_tt_subProc(ttBid = "tt2b")],
            'ttbb' : [get_tt_subProc(ttBid = "ttbb")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")]
        },
        'TTTo2L2Nu'  : {
            'ttb' : [get_tt_subProc(ttBid = "ttb")],
            'tt2b' : [get_tt_subProc(ttBid = "tt2b")],
            'ttbb' : [get_tt_subProc(ttBid = "ttbb")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")]
        },
        'TTToSemiLeptonic'  : {
            'ttb' : [get_tt_subProc(ttBid = "ttb")],
            'tt2b' : [get_tt_subProc(ttBid = "tt2b")],
            'ttbb' : [get_tt_subProc(ttBid = "ttbb")],
            'ttC' : [get_tt_subProc(ttBid = "ttC")],
            'ttLF' : [get_tt_subProc(ttBid = "ttLF")]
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


preselections = [dileptonic_presel_spanet()]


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
                ColOut("MET", ["pt_corr", "phi_corr", "sin_phi_corr", "cos_phi_corr"]),
                # ColOut("LHENeutrino", ["pt", "eta", "phi", "sin_phi", "cos_phi"]),
                ColOut(
                    "JetGood",
                    [
                        "pt", "eta", "phi", "sin_phi", "cos_phi",
                        "btagDeepFlavB", "mass", "bRegCorr", "btag_L", "btag_M", "btag_T"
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
    workflow = ttHbb_DL_assign_export,
    skim = skim,
    # save_skimmed_files = "/data/dust/user/phnattla/ttHbb_Run3/skims/flatMass_ttHbb_skims_DL_Run2",
    preselections = preselections,
    categories = categories,
    # weights_classes = weights_classes,
    weights = weights,
    variations = variations,
    variables = {
        **basic_DL_histograms,
        "mXt" : HistConf([
            Axis(
                coll="Event", 
                field="mXt", 
                bins=50, start=0, stop=500,
                label=r"$m_{bb}(\mathrm{matched to gen H})$"
            )
        ]), 
        "mXtR" : HistConf([
            Axis(
                coll="Event", 
                field="mXtR", 
                bins=50, start=0, stop=500,
                label=r"$m_{bb}(\mathrm{matched to gen H, bjet energy corr})$"
            )
        ])
    },
    columns = columns
)

# import cloudpickle
# cloudpickle.register_pickle_by_value(workflow)
# cloudpickle.register_pickle_by_value(presel_cuts)
# cloudpickle.register_pickle_by_value(obj_cuts)