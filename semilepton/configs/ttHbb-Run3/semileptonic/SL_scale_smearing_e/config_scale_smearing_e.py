from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_eq, get_nObj_min, get_HLTsel, get_nBtag, get_nBtagEq, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.lib.weights.common import weights_run3
from pocket_coffea.lib.weights.common.weights_run3 import SF_ele_trigger

from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor

import workflow_ele_scale_smearing
from workflow_ele_scale_smearing import electronScaleSmearing

import custom_cut_functions
import custom_cuts
from custom_cut_functions import *
from custom_cuts import *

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
                                                  update=True)
parameters["run_period"] = "Run3"

# now the baseline cat contains electron smearing and scale 
#categories_to_calibrate   = ["baseline","4j3b"]
#categories_trigger_sf_ele = ["baseline_triggersf_ele","4j3b_triggersf_ele"]
#categories_trigger_sf_mu  = ["baseline_triggersf_mu","4j3b_triggersf_mu"]
#categories_trigger_sf     = ["baseline_triggersf","4j3b_triggersf"]

categories_to_calibrate = ["baseline","3j2b","4j","4j2b","4j3b","5j","5j2b","5j3b","6j",">=4j",">=5j",">=6j"]
categories_trigger_sf   = ["baseline_triggersf","3j2b_triggersf","4j_triggersf","4j2b_triggersf","4j3b_triggersf","5j_triggersf","5j2b_triggersf","5j3b_triggersf","6j_triggersf",">=4j_triggersf",">=5j_triggersf",">=6j_triggersf"] 
categories_trigger_sf_ele   = ["baseline_triggersf_ele","3j2b_triggersf_ele","4j_triggersf_ele","4j2b_triggersf_ele","4j3b_triggersf_ele","5j_triggersf_ele","5j2b_triggersf_ele","5j3b_triggersf_ele","6j_triggersf_ele",">=4j_triggersf_ele",">=5j_triggersf_ele",">=6j_triggersf_ele"] 
categories_trigger_sf_mu   = ["baseline_triggersf_mu","3j2b_triggersf_mu","4j_triggersf_mu","4j2b_triggersf_mu","4j3b_triggersf_mu","5j_triggersf_mu","5j2b_triggersf_mu","5j3b_triggersf_mu","6j_triggersf_mu",">=4j_triggersf_mu",">=5j_triggersf_mu",">=6j_triggersf_mu"] 


cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons":[
			f"{localdir}/datasets/DATA_EGamma.json",
            f"{localdir}/datasets/DATA_SingleMuon.json",
            f"{localdir}/datasets/signal_MC.json",
            f"{localdir}/datasets/background_MC.json",
			
		],
        "filter" : {
            "samples": [
				"DATA_EGamma",
				"DATA_SingleMuon",
				#"TTH_Hto2B",
				#"TTHtoNon2B",
				#"TTTo2L2Nu",
                "TTToLNu2Q",
                "SingleTop",
                "WJetsToLNu"
            ],
            "samples_exclude" : [],
            "year": ['2022_preEE','2022_postEE']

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

    workflow = electronScaleSmearing,
    
    skim = [get_nPVgood(1),
            eventFlags,
            goldenJson,
            get_nObj_min(3, 15., "Jet"),
            get_HLTsel(primaryDatasets=["SingleEle", "SingleMuon"],),
            get_JetVetoMap("JetVetoMaps")
        ],

    preselections = [semileptonic_presel], # >=3j, >=1b
    categories = {
        "baseline": [passthrough],
        "3j2b"  : [get_nObj_eq(3, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "4j2b"  : [get_nObj_eq(4, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "4j3b"  : [get_nObj_eq(4, coll="JetGood"),get_nBtagEq(3, coll="BJetGood")],
        "5j2b"  : [get_nObj_eq(5, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "5j3b"  : [get_nObj_eq(5, coll="JetGood"),get_nBtagEq(3, coll="BJetGood")],
        "4j"    : [get_nObj_eq(4, coll="JetGood")],
        "5j"    : [get_nObj_eq(5, coll="JetGood")],
        "6j"    : [get_nObj_eq(6, coll="JetGood")],
        ">=4j"  : [get_nObj_min(4, coll="JetGood")],
        ">=5j"  : [get_nObj_min(5, coll="JetGood")],
        ">=6j"  : [get_nObj_min(6, coll="JetGood")],
        "baseline_triggersf": [passthrough],
        "3j2b_triggersf"  : [get_nObj_eq(3, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "4j2b_triggersf"  : [get_nObj_eq(4, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "4j3b_triggersf"  : [get_nObj_eq(4, coll="JetGood"),get_nBtagEq(3, coll="BJetGood")],
        "5j2b_triggersf"  : [get_nObj_eq(5, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "5j3b_triggersf"  : [get_nObj_eq(5, coll="JetGood"),get_nBtagEq(3, coll="BJetGood")],
        "4j_triggersf"    : [get_nObj_eq(4, coll="JetGood")],
        "5j_triggersf"    : [get_nObj_eq(5, coll="JetGood")],
        "6j_triggersf"    : [get_nObj_eq(6, coll="JetGood")],
        ">=4j_triggersf"  : [get_nObj_min(4, coll="JetGood")],
        ">=5j_triggersf"  : [get_nObj_min(5, coll="JetGood")],
        ">=6j_triggersf"  : [get_nObj_min(6, coll="JetGood")],
        "baseline_triggersf_ele": [passthrough],
        "3j2b_triggersf_ele"  : [get_nObj_eq(3, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "4j2b_triggersf_ele"  : [get_nObj_eq(4, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "4j3b_triggersf_ele"  : [get_nObj_eq(4, coll="JetGood"),get_nBtagEq(3, coll="BJetGood")],
        "5j2b_triggersf_ele"  : [get_nObj_eq(5, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "5j3b_triggersf_ele"  : [get_nObj_eq(5, coll="JetGood"),get_nBtagEq(3, coll="BJetGood")],
        "4j_triggersf_ele"    : [get_nObj_eq(4, coll="JetGood")],
        "5j_triggersf_ele"    : [get_nObj_eq(5, coll="JetGood")],
        "6j_triggersf_ele"    : [get_nObj_eq(6, coll="JetGood")],
        ">=4j_triggersf_ele"  : [get_nObj_min(4, coll="JetGood")],
        ">=5j_triggersf_ele"  : [get_nObj_min(5, coll="JetGood")],
        ">=6j_triggersf_ele"  : [get_nObj_min(6, coll="JetGood")],
        "baseline_triggersf_mu": [passthrough],
        "3j2b_triggersf_mu"  : [get_nObj_eq(3, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "4j2b_triggersf_mu"  : [get_nObj_eq(4, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "4j3b_triggersf_mu"  : [get_nObj_eq(4, coll="JetGood"),get_nBtagEq(3, coll="BJetGood")],
        "5j2b_triggersf_mu"  : [get_nObj_eq(5, coll="JetGood"),get_nBtagEq(2, coll="BJetGood")],
        "5j3b_triggersf_mu"  : [get_nObj_eq(5, coll="JetGood"),get_nBtagEq(3, coll="BJetGood")],
        "4j_triggersf_mu"    : [get_nObj_eq(4, coll="JetGood")],
        "5j_triggersf_mu"    : [get_nObj_eq(5, coll="JetGood")],
        "6j_triggersf_mu"    : [get_nObj_eq(6, coll="JetGood")],
        ">=4j_triggersf_mu"  : [get_nObj_min(4, coll="JetGood")],
        ">=5j_triggersf_mu"  : [get_nObj_min(5, coll="JetGood")],
        ">=6j_triggersf_mu"  : [get_nObj_min(6, coll="JetGood")],
    },

    weights_classes = common_weights + [SF_ele_trigger],
    weights = {
        "common": {
			"inclusive": ["genWeight", "lumi","XS",
                          "pileup",
                          "sf_ele_reco", "sf_ele_id", #"sf_ele_trigger_egm",
                          "sf_mu_id", "sf_mu_iso", #"sf_mu_trigger",
                          ],
            "bycategory" : {cat : ["sf_ele_trigger_egm"] for cat in categories_trigger_sf_ele } | { cat : ["sf_mu_trigger"] for cat in categories_trigger_sf_mu } | { cat : ["sf_mu_trigger", "sf_ele_trigger_egm"] for cat in categories_trigger_sf}
        },
        "bysample": {
        }
    },

    variations = {
        "weights": {
            "common": {
                "inclusive": ["pileup", 
                              "sf_ele_reco", 
                              "sf_ele_id",
                              #"sf_ele_trigger_egm", 
                              "sf_mu_id", 
                              "sf_mu_iso",
                              #"sf_mu_trigger"
                              ],
                "bycategory" : {cat : ["sf_ele_trigger_egm"] for cat in categories_trigger_sf_ele } | { cat : ["sf_mu_trigger"] for cat in categories_trigger_sf_mu} | { cat : ["sf_mu_trigger", "sf_ele_trigger_egm"] for cat in categories_trigger_sf}
            },
            "bysample": {
            }
        },
        "shape": {
            "common":{
                "inclusive": []#"ele_smearing","ele_scale"]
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
        #**jet_taggers_hists(name="jet", coll="JetGood", pos=0),
        #**jet_taggers_hists(name="jet", coll="JetGood", pos=1),
        #**jet_taggers_hists(name="jet", coll="JetGood", pos=2),
        #**jet_taggers_hists(name="jet", coll="JetGood", pos=3),
        #**jet_taggers_hists(name="jet", coll="JetGood", pos=4),
        #**jet_taggers_hists(name="bjet",coll="BJetGood", pos=0),
        #**jet_taggers_hists(name="bjet",coll="BJetGood", pos=1),
        #**jet_taggers_hists(name="bjet",coll="BJetGood", pos=2),
        #**jet_taggers_hists(name="bjet",coll="BJetGood", pos=3),
        #**jet_taggers_hists(name="bjet",coll="BJetGood", pos=4),
        **met_hists(coll="PuppiMET"),

        "jets_Ht" : HistConf(
            [Axis(coll="events", field="JetGood_Ht", bins=50, start=0, stop=1000, label="Jets $H_T$ [GeV]")]
        )
    },
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow_ele_scale_smearing)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
