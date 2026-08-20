from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import *
from pocket_coffea.parameters.histograms import *
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters import defaults as param_defaults
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.columns_manager import ColOut
from pocket_coffea.lib.calibrators.common import default_calibrators_sequence
from pocket_coffea.lib.calibrators.common import JetsCalibrator, JetsCalibratorCorrlib, METCalibrator, ElectronsScaleCalibrator

# import workflow
from workflow_spanet import ttHbb_DL_spanet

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
    f"{config_dir}/common_config/common_parameters/dileptonic/object_preselection_DL_Run3_spanet.yaml",
    f"{config_dir}/common_config/common_parameters/dileptonic/hlt_triggers_Run3_DL.yaml",
    # f"{config_dir}/common_config/common_parameters/dileptonic/jets_calibration_Run3_DL.yaml",
    # f"{config_dir}/common_config/common_parameters/dileptonic/lepton_scale_factors_Run3_DL.yaml",
    # f"{config_dir}/common_config/common_parameters/dileptonic/btagging_fixedWP_Run3_DL.yaml",
    # f"{config_dir}/common_config/common_parameters/dileptonic/btagging_fixedWP_Run3_DL_ttsplit.yaml",
    # f"{config_dir}/params/pileup_2024.yaml",
    update=True)

# ttH_mX_samps = [f"MC_ttHToBB_M-{mX}" for mX in np.arange(20,500,5)]
ttH_mX_samps = ["MC_ttHToBB_M-100"]

datasets = {
    "jsons":[
        # f"{config_dir}/datasets/files_skim_2024.json"
        f"{config_dir}/datasets/files_MC_ttH_M-X_2024_DL.json"
    ],
    "filter" : {
        "samples": ttH_mX_samps,
        "samples_exclude" : [],
        "year": ["2024"]
    },
    "subsamples": {
        #subdivide tt sample according to additional jets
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
    # "baseline_ee" : [custom_get_dilepton(selec = "ee")],
    # "baseline_em" : [custom_get_dilepton(selec = "em")],
    # "baseline_mm" : [custom_get_dilepton(selec = "mm")],
    "3j3b_all": [get_nBtagMin(3)],
    # "3j3b_ee": [get_nBtagMin(3), custom_get_dilepton(selec = "ee")],
    # "3j3b_em": [get_nBtagMin(3), custom_get_dilepton(selec = "em")],
    # "3j3b_mm": [get_nBtagMin(3), custom_get_dilepton(selec = "mm")],

    "baseline_all_DYcuts" : [dileptonic_presel_DYcuts()],
    "3j3b_all_DYcuts" : [dileptonic_presel_DYcuts(), get_nBtagMin(3)],
}

weights_classes = common.common_weights
# weights_classes = common.common_weights + [SF_btag_fixed_wp_kinfit, SF_top_pt, SF_trigger_DL]
weights = {
    "common": {
        "inclusive": [
            # "sf_trigger_DL",
            # "sf_btag_fixed_wp_kinfit",
            "genWeight",
            "lumi",
            "XS",
            # "pileup",
            # "sf_ele_reco",
            # "sf_ele_id",
            # "sf_mu_id",
            # "sf_mu_iso", 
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
        # },
        # "TTBBto2L2Nu": {
        #     "inclusive": ["sf_top_pt"],
        # },
        # "TTBBtoLNu2Q": {
        #     "inclusive": ["sf_top_pt"],
        # }
    }
}

variations = {
    "weights": {
        "common": {
            "inclusive": [
                # "pileup", 
                # "sf_ele_reco", 
                # "sf_ele_id", 
                # "sf_mu_id", 
                # "sf_mu_iso", 
                # "sf_btag_fixed_wp_kinfit"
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
                # "jet_calibration_corrlib"
            ]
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
                    "btagUParTAK4B", "btag_L", "btag_M", "btag_T", "btag_XT", "btag_XXT",
                    "mass", "pt_reg", "mass_reg", "pt_reg_nu", "mass_reg_nu"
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
    skim = skim,
    preselections = preselections,
    categories = categories,
    weights_classes = weights_classes,
    weights = weights,
    # calibrators = [JetsCalibratorCorrlib, METCalibrator],
    calibrators=[],
    # calibrators = [JetsCalibrator, METCalibrator, ElectronsScaleCalibrator],
    # calibrators = [JetsCalibratorCorrlib, METCalibrator, ElectronsScaleCalibrator],
    variations = variations,
    variables = basic_DL_histograms, 
    columns=columns
)

# import cloudpickle
# cloudpickle.register_pickle_by_value(workflow)
# cloudpickle.register_pickle_by_value(presel_cuts)
# cloudpickle.register_pickle_by_value(obj_cuts)
