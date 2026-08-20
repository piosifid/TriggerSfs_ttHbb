from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import *
from pocket_coffea.parameters.histograms import *
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters import defaults as param_defaults
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.columns_manager import ColOut

# import workflow_assign_export
from workflow_data_MC import ttHbb_DL_data_MC

# import common_config.common_cuts.dileptonic_presel_functions as presel_cuts
# import common_config.common_cuts.cut_objects as obj_cuts
# import custom_cuts
from common_config.common_cuts.dileptonic_presel_functions import *
from common_config.common_cuts.cut_objects import *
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
    # f"{config_dir}/parameters/hlt_triggers_DL.yaml",
    # f"{config_dir}/parameters/lepton_scale_factors_DL.yaml",
    f"{config_dir}/parameters/object_preselection_DL_Run2.yaml",
    update=True)

datasets = {
    "jsons":[
        # f"{config_dir}/datasets/samples_skim_UL2018_DL.json",
        f"{config_dir}/datasets/samples_skim_UL2018_DL.json",
    ],
    "filter" : {
        "samples": [
            "DATA_MuonEG",
            "DATA_DoubleMuon",
            "DATA_SingleMuon",
            ## "DATA_DoubleEle",
            ## "DATA_SingleEle",
            "DATA_EGamma",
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
        # "year": ['2022_preEE','2023_preBPix','2023_postBPix']
    },
    "subsamples": {
        'DATA_MuonEG'  : {'rmOverlap' : [
            get_HLTsel(primaryDatasets=["MuonEG"])] #i.e. HLT_eleXX_muXX
        },
        'DATA_DoubleMuon'  : {'rmOverlap' : [
            get_HLTsel(primaryDatasets=["DoubleMuon"]), #i.e. HLT_muXX_muXX
            get_HLTsel(primaryDatasets=["MuonEG"], invert=True)] #i.e. NOT selected by HLT_eleXX_muXX
        },
        'DATA_DoubleEle'  : {'rmOverlap' : [
            get_HLTsel(primaryDatasets=["DoubleEle",]), #i.e. HLT_eleXX_eleXX
            get_HLTsel(primaryDatasets=["MuonEG", "DoubleMuon"], invert=True)] #i.e. NOT selected by one above
        },
        'DATA_SingleMuon'  : {'rmOverlap' : [
            get_HLTsel(primaryDatasets=["SingleMuon"]), #i.e. HLT_muXX
            get_HLTsel(primaryDatasets=["MuonEG", "DoubleMuon", "DoubleEle"], invert=True)] #i.e. NOT selected by one above
        },
        'DATA_SingleEle'  : {'rmOverlap' : [
            get_HLTsel(primaryDatasets=["SingleEle"]), #i.e. HLT_eleXX
            get_HLTsel(primaryDatasets=["MuonEG", "DoubleMuon", "SingleMuon", "DoubleEle"], invert=True)] #i.e. NOT selected by one above
        },
        # EGamma dataset exists only for 2018, it is singleEle and doubleEle merged. 
        # The corresponding subsamples above will therefore not be created for 2018.
        # 'DATA_EGamma'  : {'rmOverlap' : [  
        #     get_HLTsel(primaryDatasets=["DoubleEle", "SingleEle"]), #i.e. HLT_eleXX_eleXX OR HLT_eleXX
        #     get_HLTsel(primaryDatasets=["MuonEG", "DoubleMuon", "SingleMuon"], invert=True)] #i.e. NOT selected by one above
        # },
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
}

weights_classes = common.common_weights
weights = {
    "common": {
        "inclusive": [
            "genWeight",
            "lumi",
            "XS",
            "pileup",
            "sf_ele_reco",
            "sf_ele_id",
            # "sf_ele_trigger",
            "sf_mu_id",
            "sf_mu_iso", 
            "sf_btag",
            "sf_jet_puId"
        ],
        "bycategory" : {}
    },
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
                "sf_btag",
                "sf_jet_puId"
            ],
            "bycategory" : {}
        },

    },
    "shape": {
        "common":{
            "inclusive": []
        }
    }
}


cfg = Configurator(
    parameters = parameters,
    datasets = datasets,
    workflow = ttHbb_DL_data_MC,
    skim = skim,
    # save_skimmed_files = "/net/data_cms1b/user/nattland/ttHbb/Run2_skims_DL",
    preselections = preselections,
    categories = categories,
    # weights_classes = weights_classes,
    weights = weights,
    variations = variations,
    variables = {
        **basic_DL_histograms,
    }
    # columns = columns
)

# import cloudpickle
# cloudpickle.register_pickle_by_value(workflow)
# cloudpickle.register_pickle_by_value(presel_cuts)
# cloudpickle.register_pickle_by_value(obj_cuts)