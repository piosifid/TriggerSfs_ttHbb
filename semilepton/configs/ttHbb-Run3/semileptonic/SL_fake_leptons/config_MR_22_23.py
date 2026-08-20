from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_eq, get_nObj_min, get_HLTsel, get_nBtagMin, get_nBtagEq, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.lib.weights.common import weights_run3
from pocket_coffea.lib.weights.common.weights_run3 import SF_ele_trigger
from pocket_coffea.lib.calibrators.common.common import JetsCalibratorCorrlib, METCalibrator, ElectronsScaleCalibrator

from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor

import workflow_btagSF_MR as workflow
from workflow_btagSF_MR import btagSFfixedWP

import custom_cut_functions
import custom_cuts
from custom_cut_functions import *
from custom_cuts import *
import custom_weights
from custom_weights import *

import os
localdir = os.path.dirname(os.path.abspath(__file__))

# Loading default parameters
from pocket_coffea.parameters import defaults
default_parameters = defaults.get_default_parameters()
defaults.register_configuration_dir("config_dir", localdir+"/params")


parameters = defaults.merge_parameters_from_files(default_parameters,
                                                  f"{localdir}/params/object_preselection_SL.yaml",
                                                  f"{localdir}/params/HLT_prescaled.yaml",
                                                  f"{localdir}/params/triggers_MR.yaml",
                                                  f"{localdir}/params/btagging.yaml",
                                                  f"{localdir}/params/lepton_scale_factors.yaml",
                                                  f"{localdir}/params/plotting_style.yaml",
                                                  f"{localdir}/params/variations.yaml",
                                                  f"{localdir}/params/jets_calibration.yaml",
                                                  update=True)
parameters["run_period"] = "Run3"
prescaled_cat = ["baseline_MR_loose_ps", "2j2b_MR_loose_ps", "3j2b_MR_loose_ps", "4j2b_MR_loose_ps",
                "baseline_MR_tight_ps", "2j2b_MR_tight_ps", "3j2b_MR_tight_ps", "4j2b_MR_tight_ps",
                 ]

cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons":[
            f"{localdir}/datasets/DATA_EGamma.json",
            f"{localdir}/datasets/DATA_SingleMuon.json",
            f"{localdir}/datasets/signal_MC.json",
            f"{localdir}/datasets/background_MC.json",
            f"{localdir}/datasets/minor_background_MC.json",
            f"{localdir}/datasets/2024_datasets.json",
			
		],
        "filter" : {
            "samples": [
                #"DATA_EGamma",
				#"DATA_SingleMuon",
				"TTH_Hto2B", 
				#"TTHtoNon2B",
				#"TTTo2L2Nu",
                #"TTToLNu2Q",
                #"TTBBtoLNu2Q_4FS",
                #"TWminus",
                #"TWplus",
                #"TBbarQ_t-channel",
                #"TbarBQ_t-channel",
                #"TBbarLNuB_s-channel",
                #"TbarBLNuB_s-channel",
                #"WJetsToLNu",
                #"ZZ",
                #"WW",
                #"WZ",
                #"TTLL_ML_to50",
                #"TTLL_ML_50",
                #"TTNuNu",
                #"TTLNu",
                #"TTZ",
                #"DYto2L",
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
            },
            'TTBBtoLNu2Q_4FS'  : {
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
            get_nObj_min(1, 15., "Jet"),
            get_HLTsel(primaryDatasets=["SingleEle", "SingleMuon"],),
        ],

    preselections = [passthrough], 
    categories = {
        # Measurement region MR tight ID leptons >=1j, >=1b
        "baseline_MR_tight": [semileptonic_MR_tight],
        "baseline_MR_tight_ps": [semileptonic_MR_tight],
        "2j2b_MR_tight"  : [semileptonic_MR_tight, get_nObj_min(2, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "3j2b_MR_tight"  : [semileptonic_MR_tight, get_nObj_min(3, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "4j2b_MR_tight"  : [semileptonic_MR_tight, get_nObj_min(4, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "2j2b_MR_tight_ps"  : [semileptonic_MR_tight, get_nObj_min(2, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "3j2b_MR_tight_ps"  : [semileptonic_MR_tight, get_nObj_min(3, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "4j2b_MR_tight_ps"  : [semileptonic_MR_tight, get_nObj_min(4, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        # Measurement region MR loose (anti=tight) ID leptons >=1j, >=1b
        "baseline_MR_loose": [semileptonic_MR_loose],
        "baseline_MR_loose_ps": [semileptonic_MR_loose],
        "2j2b_MR_loose"     : [semileptonic_MR_loose, get_nObj_min(2, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "3j2b_MR_loose"     : [semileptonic_MR_loose, get_nObj_min(3, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "4j2b_MR_loose"     : [semileptonic_MR_loose, get_nObj_min(4, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "2j2b_MR_loose_ps"  : [semileptonic_MR_loose, get_nObj_min(2, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "3j2b_MR_loose_ps"  : [semileptonic_MR_loose, get_nObj_min(3, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "4j2b_MR_loose_ps"  : [semileptonic_MR_loose, get_nObj_min(4, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
    },

    weights_classes = common_weights + [SF_ele_trigger,SF_top_pt,SF_trigger_prescale_data],
    calibrators = [JetsCalibratorCorrlib, METCalibrator, ElectronsScaleCalibrator],
    weights = {
        "common": {
			"inclusive": ["genWeight", "lumi","XS",
                          "pileup", 
                          "sf_ele_reco", 
                          #"sf_ele_id", # not available yet for mvaTTH
                          "sf_mu_id", "sf_mu_iso", 
                          #"sf_mu_trigger", "sf_ele_trigger", #cannot be applied because of different triggers
                          ],
            "bycategory" : {  }
        },
        "bysample": {
            "TTTo2L2Nu": {
                "inclusive": ["sf_top_pt"],
            },
            "TTToLNu2Q": {
                "inclusive": ["sf_top_pt"],
            },
            "DATA_EGamma": {
                "bycategory": {
                    cat : ["sf_trigger_prescale_data"] for cat in prescaled_cat
                }
            },
            "DATA_SingleMuon": {
                "bycategory": {
                    cat : ["sf_trigger_prescale_data"] for cat in prescaled_cat
                }
                #"inclusive": ["sf_trigger_prescale_data"],
            }
        }
    },

    variations = {
        "weights": {
            "common": {
                "inclusive": ["pileup", 
                              "sf_ele_reco", 
                              #"sf_ele_id",
                              "sf_mu_id", "sf_mu_iso",
                              #"sf_mu_trigger", "sf_ele_trigger",
                              ],
                "bycategory" : { } 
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
        **count_hist(name="nJets", coll="JetGood",bins=10, start=2, stop=12),
        **count_hist(name="nBJets", coll="BJetGood",bins=14, start=0, stop=14),
        **count_hist(name="nLeptons", coll="LeptonGood",bins=3, start=0, stop=3),
        **count_hist(name="nLeptons", coll="LeptonLoose",bins=3, start=0, stop=3),
        **lepton_hists(coll="LeptonGood",pos=0),
        **lepton_hists(coll="ElectronGood",pos=0),
        **lepton_hists(coll="MuonGood",pos=0),
        **lepton_hists(coll="LeptonLoose",pos=0),
        **lepton_hists(coll="ElectronLoose",pos=0),
        **lepton_hists(coll="MuonLoose",pos=0),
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
        "psweight_EGamma" : HistConf(
            [Axis(coll="events", field="SFdata_DATA_EGamma", bins=100, start=0, stop=1000, label="ps_weight_Electron")],
            only_samples=["DATA_EGamma"]
        ),
        "psweight_Muon" : HistConf(
            [Axis(coll="events", field="SFdata_DATA_SingleMuon", bins=100, start=0, stop=1000, label="ps_weight_Muon")],
            only_samples=["DATA_SingleMuon"]
        )
    },
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
cloudpickle.register_pickle_by_value(custom_weights)
