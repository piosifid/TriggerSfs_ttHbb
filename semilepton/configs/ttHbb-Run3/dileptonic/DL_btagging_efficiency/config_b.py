from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import *
from pocket_coffea.parameters.histograms import *
from pocket_coffea.parameters.histograms import count_hist, HistConf, Axis
from pocket_coffea.parameters.cuts import passthrough

import workflow
from workflow import ttHbb_Run3Test

from common_config.common_cuts.dileptonic_presel_functions import *
from common_config.common_cuts.dileptonic_presel import *
# from CustomWeights import *
from common_config.common_functions.basic_histo_config_DL import basic_DL_histograms
from common_config.common_functions.custom_weights_DL import *
from histConfigBtagEfficiency import btag_sf_hist
import os
localdir = os.path.dirname(os.path.abspath(__file__))

# Loading default parameters
from pocket_coffea.parameters import defaults
default_parameters = defaults.get_default_parameters()
defaults.register_configuration_dir("config_dir", localdir+"/params")


# import cloudpickle
# cloudpickle.register_pickle_by_value(workflow)
# cloudpickle.register_pickle_by_value(custom_cut_functions)
# cloudpickle.register_pickle_by_value(custom_cuts)


year = "2023_postBPix"
parameters = defaults.merge_parameters_from_files(
    default_parameters,
    f"{localdir}/params/object_preselection_btag_effi.yaml",
    f"{localdir}/params/triggers_DL.yaml",
    f"{localdir}/params/btagging.yaml",
    update=True
)
parameters["run_period"] = "Run3"
parameters["jets_calibration"]["apply_jec_nominal"][year] = True ##CHANGED??
parameters["lepton_scale_factors"]["electron_sf"]["apply_ele_scale_and_smearing"][year] = False

cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons":[
			f"{localdir}/datasets/Run3_MC_ttBkg.json",
			f"{localdir}/datasets/Run3_MC_SIG.json",
			f"{localdir}/datasets/Run3_MC_otherBKG.json",
		],
        "filter" : {
            "samples": [
				"TTTo2L2Nu",
				"TTToLNu2Q",
				"DYJetsToLL",
				"WtoLNu+jets",
				"TWto2L2Nu",
				"WWto2L2Nu",
				"WZto3LNu",
				"ZZto2L2Nu",
				"TTLL",
				"TTNuNu",
				"TTLNu",
				"TTZ-ZtoQQ",
				"TTH_Hto2B",
            ],
            "samples_exclude" : [],
            "year": [year]
        },
        "subsamples": {
        }
    },

    workflow = ttHbb_Run3Test,

    skim = [get_nPVgood(1), eventFlags, goldenJson],
    preselections = [passthrough],
    # preselections = [dileptonic_presel_nobtag],
    categories = {
        "baseline": [passthrough],
    },

    weights = {
        "common": {
			"inclusive": [],
            "bycategory" : {}
        },
        "bysample": {
        }
    },

    variations = {
        "weights": {
            "common": {
                "inclusive": [],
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
