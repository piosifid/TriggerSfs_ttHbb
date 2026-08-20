from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.columns_manager import ColOut
from pocket_coffea.lib.cut_functions import  get_nObj_eq, get_nObj_min, get_HLTsel, get_nBtagMin, get_nBtagEq, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.lib.weights.common import weights_run3
from pocket_coffea.lib.weights.common.weights_run3 import SF_ele_trigger

#import configs
import workflow_genmatching
import custom_cuts
from custom_cuts import semilep_lhe, semilep_lhe_notau
from workflow_genmatching import ttHbbPartonMatchingProcessorFull
import custom_cut_functions as custom_cut_functions
import custom_cuts as custom_cuts
from custom_cut_functions import *
from custom_cuts import *

import custom_weights
from custom_weights import *
import jet_parton_matching 
from jet_parton_matching import *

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
                                                  f"{localdir}/params/variations.yaml",
                                                  update=True)

parameters["run_period"] = "Run3"

cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons": [
            f"{localdir}/datasets/minor_background_MC.json",
            f"{localdir}/datasets_skim/datasets_definition.json",
        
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
                "TTLL_ML_to50",
                "TTLL_ML_50",
                "TTNuNu",
                "TTLNu",
                "TTZ",
                "DYJetsToLL", 
                ],
            "samples_exclude" : [],
            "year": ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']
        }
    },

    workflow = ttHbbPartonMatchingProcessorFull,
    workflow_options = {"parton_jet_max_dR": 0.3,
                        "parton_jet_max_dR_postfsr": 1.0,
                        "dump_columns_as_arrays_per_chunk": "root://eoscms.cern.ch//eos/cms/store/group/phys_higgs/ttHbb/ntuples/semileptonic_ttH_export/"}, 
    
    skim = [
        get_nPVgood(1),
        eventFlags,
        goldenJson,
        get_nObj_min(4, 15., coll="Jet"),
        get_nBtagMin(3, 15., coll="Jet", wp="M"),
        get_HLTsel(["SingleEle", "SingleMuon"])], 
    
    preselections = [semileptonic_presel],
    categories = {
        "baseline": [semilep_lhe],
    },

    weights= {
        "common": {
            "inclusive": [
                    "genWeight", "lumi","XS",
                    "pileup",
                    "sf_ele_reco", "sf_ele_id",
                    "sf_mu_id", "sf_mu_iso",
                    "sf_mu_trigger", "sf_ele_trigger",
                    "sf_btag_fixed_wp"
            ],
            "bycategory": {},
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
    weights_classes = common_weights + [SF_ele_trigger,SF_top_pt,SF_btag_fixed_wp],
    variations = {
        "weights": {"common": {"inclusive": [], "bycategory": {}}, "bysample": {}},
    },
    
    variables = {},
    columns = {
        "common": {
            "bycategory": {
                    "baseline": [
                        ColOut(
                            "JetGood",
                            ["pt", "eta", "phi", "hadronFlavour", "btagRobustParTAK4B", "btag_L", "btag_M", "btag_T","btag_XT", "btag_XXT"], flatten=False
                        ),
                        ColOut("LeptonGood",
                               ["pt","eta","phi"],flatten=False,
                               pos_end=1, store_size=False),
                        ColOut("MET", ["phi","pt","significance"], flatten=False),
                    ]
                }
        },
        "bysample":{
            "TTH_Hto2B": {
                "inclusive": [
                        ColOut("PartonInitial", ["pt", "eta", "phi", "mass", "pdgId", "provenance"], flatten=False),
                        ColOut("PartonLastCopy",["pt", "eta", "phi","mass", "pdgId", "provenance",], flatten=False),
                        ColOut("PartonInitialMatched",["pt", "eta", "phi","mass", "pdgId", "provenance",], flatten=False),
                        ColOut("PartonLastCopyMatched",["pt", "eta", "phi","mass", "pdgId", "provenance",], flatten=False),
                        ColOut(
                            "JetGood",
                            ["pt", "eta", "phi", "hadronFlavour", "btagRobustParTAK4B", "btag_L", "btag_M", "btag_T","btag_XT", "btag_XXT"], flatten=False
                        ),
                        ColOut(
                            "JetGoodMatched",
                            [
                                "pt",
                                "eta",
                                "phi",
                                "hadronFlavour",
                                "btagRobustParTAK4B",
                                "btag_L", "btag_M", "btag_T","btag_XT", "btag_XXT", 
                                "dRMatchedJet",
                                "provenance"
                            ], flatten=False
                        ),
                        
                        ColOut("LeptonGood",
                               ["pt","eta","phi"],flatten=False,
                               pos_end=1, store_size=False),
                        ColOut("MET", ["phi","pt","significance"], flatten=False),
                        ColOut("Generator",["x1","x2","id1","id2","xpdf1","xpdf2"], flatten=False),
                        ColOut("LeptonGenLevel",["pt","eta","phi","mass","pdgId"], flatten=False),
                        ColOut("HiggsGen",
                               ["pt","eta","phi","mass","pdgId"],
                               pos_end=1, store_size=False, flatten=False),
                        ColOut("TopGen",
                               ["pt","eta","phi","mass","pdgId"],
                               pos_end=1, store_size=False, flatten=False),
                        ColOut("AntiTopGen",
                               ["pt","eta","phi","mass","pdgId"],
                               pos_end=1, store_size=False, flatten=False),
                        ColOut("ISR",
                               ["pt","eta","phi","mass","pdgId"],
                                 pos_end=1, store_size=False, flatten=False),
                    ],
                },
                "TTHtoNon2B": {
                    "inclusive": [
                        ColOut("PartonInitial", ["pt", "eta", "phi", "mass", "pdgId", "provenance"], flatten=False),
                        ColOut("PartonLastCopy",["pt", "eta", "phi","mass", "pdgId", "provenance",], flatten=False),
                        ColOut("PartonInitialMatched",["pt", "eta", "phi","mass", "pdgId", "provenance",], flatten=False),
                        ColOut("PartonLastCopyMatched",["pt", "eta", "phi","mass", "pdgId", "provenance",], flatten=False),
                        ColOut(
                            "JetGood",
                            ["pt", "eta", "phi", "hadronFlavour", "btagRobustParTAK4B","btag_L", "btag_M", "btag_T","btag_XT", "btag_XXT"], flatten=False # to fix
                        ),
                        ColOut(
                            "JetGoodMatched",
                            [
                                "pt",
                                "eta",
                                "phi",
                                "hadronFlavour",
                                "btagRobustParTAK4B",
                                "btag_L", "btag_M", "btag_T","btag_XT", "btag_XXT",
                                "dRMatchedJet",
                                "provenance"
                            ], flatten=False
                        ),
                        
                        ColOut("LeptonGood",
                               ["pt","eta","phi"],flatten=False,
                               pos_end=1, store_size=False),
                        ColOut("MET", ["phi","pt","significance"], flatten=False),
                        ColOut("Generator",["x1","x2","id1","id2","xpdf1","xpdf2"], flatten=False),
                        ColOut("LeptonGenLevel",["pt","eta","phi","mass","pdgId"], flatten=False),
                        ColOut("HiggsGen",
                               ["pt","eta","phi","mass","pdgId"],
                               pos_end=1, store_size=False, flatten=False),
                        ColOut("TopGen",
                               ["pt","eta","phi","mass","pdgId"],
                               pos_end=1, store_size=False, flatten=False),
                        ColOut("AntiTopGen",
                               ["pt","eta","phi","mass","pdgId"],
                               pos_end=1, store_size=False, flatten=False),
                        ColOut("ISR",
                               ["pt","eta","phi","mass","pdgId"],
                                 pos_end=1, store_size=False, flatten=False),
                    ],
                }
        }
    },
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow_genmatching)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
cloudpickle.register_pickle_by_value(custom_weights)
cloudpickle.register_pickle_by_value(jet_parton_matching)