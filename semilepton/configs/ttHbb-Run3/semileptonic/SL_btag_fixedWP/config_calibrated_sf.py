from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_eq, get_nObj_min, get_HLTsel, get_nBtagMin, get_nBtagEq, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.lib.weights.common import weights_run3
from pocket_coffea.lib.weights.common.weights_run3 import SF_ele_trigger

from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor

import workflow_btagSF
from workflow_btagSF import btagSFfixedWP

import custom_cut_functions
import custom_cuts
from custom_cut_functions import *
from custom_cuts import *
import CustomWeights
from CustomWeights import *
from histConfigBtagEfficiency import btag_sf_hist

import os
localdir = os.path.dirname(os.path.abspath(__file__))

# Loading default parameters
from pocket_coffea.parameters import defaults
default_parameters = defaults.get_default_parameters()
defaults.register_configuration_dir("config_dir", localdir+"/params")


parameters = defaults.merge_parameters_from_files(default_parameters,
                                                  f"{localdir}/params/object_preselection_SL.yaml",
                                                  f"{localdir}/params/triggers_SL.yaml",
                                                  f"{localdir}/params/btagging_multipleWP.yaml",
                                                  f"{localdir}/params/lepton_scale_factors.yaml",
                                                  f"{localdir}/params/plotting_style.yaml",
                                                  f"{localdir}/params/variations.yaml",
                                                  f"{localdir}/params/jets_calibration.yaml",
                                                  f"{localdir}/params/btagSF_calibration.yaml",
                                                  update=True)
parameters["run_period"] = "Run3"

categories_btag_sf   = ["btagSF_calib","4j_btag","4j2b_btag","4j3b_btag","5j_btag","5j2b_btag","5j3b_btag","6j_btag","m=4j_btag","m=5j_btag","m=6j_btag"]
cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons":[
            f"{localdir}/datasets/DATA_EGamma.json",
            f"{localdir}/datasets/DATA_SingleMuon.json",
            f"{localdir}/datasets/signal_MC.json",
            f"{localdir}/datasets/background_MC.json",
            f"{localdir}/datasets/minor_background_MC.json",
			
		],
        "filter" : {
            "samples": [
                #"DATA_EGamma",
				#"DATA_SingleMuon",
				#"TTH_Hto2B", 
				#"TTHtoNon2B",
				#"TTTo2L2Nu",
                "TTToLNu2Q",
                #"TWminus",
                #"TWplus",
                #"WJetsToLNu",
                #"ZZ",
                #"WW",
                #"WZ",
                #"TTLL_ML_to50",
                #"TTLL_ML_50",
                #"TTNuNu",
                #"TTLNu",
                #"TTZ",
                #"DYto2L-2Jets_MLL-10to50",
                #"DYto2L-2Jets_MLL-50", 
			],
            "samples_exclude" : [],
            "year": ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix'] 

        },
        "subsamples": {
            'DATA_EGamma'  : {
                'DATA_EGamma' : [get_HLTsel(primaryDatasets=["SingleEle"])]
            },
            'DATA_SingleMuon' : {
                'DATA_SingleMuon' : [get_HLTsel(primaryDatasets=["SingleMuon"]),
                                     get_HLTsel(primaryDatasets=["SingleEle"], invert=True)]
            },
            'TTToLNu2Q'  : {
                'ttB' : [get_ttB_id(ttBid = "ttB")],
			    'ttC' : [get_ttB_id(ttBid = "ttC")],
                'ttLF': [get_ttB_id(ttBid = "ttLF")]
            }
        }
    },

    workflow = btagSFfixedWP,
    
    skim = [get_nPVgood(1),
            eventFlags,
            goldenJson,
            get_nObj_min(4, 15., "Jet"),
            get_HLTsel(primaryDatasets=["SingleEle", "SingleMuon"],),
        ],

    preselections = [semileptonic_presel_nobtag], # m=4j, m=0b
    categories = {
        "no_btag": [passthrough],
        "btag": [passthrough],
        "btagSF_calib" : [passthrough],
        "4j2b"  : [get_nObj_min(4, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "4j3b"  : [get_nObj_min(4, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "5j2b"  : [get_nObj_min(5, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "5j3b"  : [get_nObj_min(5, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "4j"    : [get_nObj_min(4, coll="JetGood")],
        "5j"    : [get_nObj_min(5, coll="JetGood")],
        "6j"    : [get_nObj_min(6, coll="JetGood")],
        "m=4j"  : [get_nObj_min(4, coll="JetGood")],
        "m=5j"  : [get_nObj_min(5, coll="JetGood")],
        "m=6j"  : [get_nObj_min(6, coll="JetGood")],
        "4j2b_btag"  : [get_nObj_min(4, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "4j3b_btag"  : [get_nObj_min(4, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "5j2b_btag"  : [get_nObj_min(5, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "5j3b_btag"  : [get_nObj_min(5, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "4j_btag"    : [get_nObj_min(4, coll="JetGood")],
        "5j_btag"    : [get_nObj_min(5, coll="JetGood")],
        "6j_btag"    : [get_nObj_min(6, coll="JetGood")],
        "m=4j_btag"  : [get_nObj_min(4, coll="JetGood")],
        "m=5j_btag"  : [get_nObj_min(5, coll="JetGood")],
        "m=6j_btag"  : [get_nObj_min(6, coll="JetGood")],
    },

    weights_classes = common_weights + [SF_ele_trigger,SF_btag_fixed_multiple_wp,SF_top_pt,SF_btag_calibration,SF_btag_ttbar_split],
    weights = {
        "common": {
			"inclusive": ["genWeight", "lumi","XS",
                          "pileup",
                          "sf_ele_reco", "sf_ele_id",
                          "sf_mu_id", "sf_mu_iso",
                          "sf_mu_trigger", "sf_ele_trigger",
                          ],
            "bycategory" : { 
                    cat : ["sf_btag_fixed_multiple_wp"] for cat in ["btag"]}|
                    {cat : ["sf_btag_multiplewp_calib"] for cat in categories_btag_sf
                    } 
        },
        "bysample": {
            #"TTTo2L2Nu": {
            #    "inclusive": ["sf_top_pt"],
            #},
            "TTToLNu2Q": {
                "inclusive": ["sf_top_pt", "sf_btag_ttbar_split"],
            }
        }
    },

    variations = {
        "weights": {
            "common": {
                "inclusive": ["pileup",
                              "sf_ele_reco", "sf_ele_id",
                              "sf_mu_id", "sf_mu_iso",
                              "sf_mu_trigger", "sf_ele_trigger"
                              ],
                "bycategory" : { 
                    cat : ["sf_btag_fixed_multiple_wp"] for cat in ["btag"]}|
                    {cat : ["sf_btag_multiplewp_calib"] for cat in categories_btag_sf
                    } 
            },
            "bysample": {
                "TTToLNu2Q": {
                    "inclusive": ["sf_btag_ttbar_split"],
                }
            }
        },
        "shape": {
            "common":{
                "inclusive": []
            }
        }
    },
    
    variables = {
        **count_hist(name="nJets", coll="JetGood",bins=10, start=2, stop=12),
        **count_hist(name="nBJets", coll="BJetGood",bins=14, start=0, stop=14),
        **count_hist(name="nLeptons", coll="LeptonGood",bins=3, start=0, stop=3),
        **lepton_hists(coll="LeptonGood",pos=0),
        **lepton_hists(coll="ElectronGood",pos=0),
        **lepton_hists(coll="MuonGood",pos=0),
        **jet_hists(name="jet", coll="JetGood", pos=0),
        **jet_hists(name="jet", coll="JetGood", pos=1),
        **jet_hists(name="jet", coll="JetGood", pos=2),
        **jet_hists(name="jet", coll="JetGood", pos=3),
        **jet_hists(name="jet", coll="JetGood", pos=4),
        **jet_hists(name="bjet",coll="BJetGood", pos=0),
        **jet_hists(name="bjet",coll="BJetGood", pos=1),
        **jet_hists(name="bjet",coll="BJetGood", pos=2),
        **jet_hists(name="bjet",coll="BJetGood", pos=3),
        **jet_hists(name="bjet",coll="BJetGood", pos=4),
        **met_hists(coll="PuppiMET"),

        "jets_Ht" : HistConf(
            [Axis(coll="events", field="JetGood_Ht", bins=50, start=0, stop=1000, label="Jets $H_T$ [GeV]")]
        ),
        "npvsGood" : HistConf(
            [Axis(coll="PV", field="npvsGood", bins=50, start=0, stop=100, label="$NGood_{vertices}$")]
        ),
        "Njet_Ht": HistConf(
            [
                Axis(coll="events", field="nJetGood",bins=[4,5,6,7,8,9,11,20],
                     type="variable",   label="N. Jets (good)"),
                Axis(coll="events", field="JetGood_Ht",
                     bins=[0,500,650,800,1000,1200,1400,1600, 1800, 2000, 5000],
                     type="variable",
                     label="Jets $H_T$ [GeV]"),
            ]
        ),
        "Njet_Ht_finerbins": HistConf(
            [
                Axis(coll="events", field="nJetGood",bins=[4,5,6,7,8,9,11,20],
                     type="variable",   label="N. Jets (good)"),
                Axis(coll="events", field="JetGood_Ht",
                     bins=[0,300,500,600,700,800,900, 1000,1100, 1200, 1300,
                           1400,1600, 1800, 2000, 3500, 5000],
                     type="variable",
                     label="Jets $H_T$ [GeV]"),
            ]
        ),

    },
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow_btagSF)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
cloudpickle.register_pickle_by_value(CustomWeights)
