from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_min, get_nObj_eq, get_HLTsel, get_nBtag, get_nBtagEq, get_nBtagMin, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common import common

from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor

import workflow_ctag
from workflow_ctag import CTagStudiesProcessor
from histConfigBtagEfficiency import btag_sf_hist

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
                                                  f"{localdir}/params/ctagging.yaml",
                                                  f"{localdir}/params/variations.yaml",
                                                  f"{localdir}/params/plotting_style.yaml",
                                                  f"{localdir}/params/lepton_scale_factors.yaml",
                                                  update=True)
parameters["run_period"] = "Run3"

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
                "DYJetsToLL"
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
            'TTTo2L2Nu'  : {
                'ttB' : [get_ttB_id(ttBid = "ttB")],
			    'ttC' : [get_ttB_id(ttBid = "ttC")],
                'ttLF': [get_ttB_id(ttBid = "ttLF")]
            }
        }
    },

    workflow = CTagStudiesProcessor,
    
    skim = [get_nPVgood(1),
            eventFlags,
            goldenJson,
            get_nObj_min(3, 15., "Jet"),
            get_HLTsel(primaryDatasets=["SingleEle", "SingleMuon"],),
            get_JetVetoMap("JetVetoMaps")
        ],

    preselections = [semileptonic_presel_nobtag], # >=3j, >=0b
    categories = {
        "baseline": [passthrough],
        "3j1b"  : [get_nObj_min(3, coll="JetGood"),get_nBtagMin(1, coll="BJetGood")],
        "3j2b"  : [get_nObj_min(3, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "4j"    : [get_nObj_min(4, coll="JetGood")],
        "4j2b"  : [get_nObj_min(4, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "4j3b"  : [get_nObj_min(4, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "5j"    : [get_nObj_min(5, coll="JetGood")],
        "5j2b"  : [get_nObj_min(5, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "5j3b"  : [get_nObj_min(5, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
        "6j"    : [get_nObj_min(6, coll="JetGood")],
        "6j2b"  : [get_nObj_min(6, coll="JetGood"),get_nBtagMin(2, coll="BJetGood")],
        "6j3b"  : [get_nObj_min(6, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
    },

    weights = {
        "common": {
			"inclusive": ["genWeight", "lumi","XS",
                          "pileup",
                          "sf_ele_reco", "sf_ele_id", # "sf_ele_trigger",
                          "sf_mu_id", "sf_mu_iso", # "sf_mu_trigger",
                          ],
            "bycategory" : {
            }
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
                              "sf_mu_id", 
                              "sf_mu_iso"
                              ],
                "bycategory" : {
                }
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
        **count_hist(name="nCvBJetParT", coll="CvBJetParT",bins=14, start=0, stop=14),
        **count_hist(name="nCvLJetParT", coll="CvLJetParT",bins=14, start=0, stop=14),
        **count_hist(name="nBJetParT", coll="BJetParT",bins=14, start=0, stop=14),
        **count_hist(name="nLeptons", coll="LeptonGood",bins=3, start=0, stop=3),
        **lepton_hists(coll="LeptonGood",pos=0),
        **lepton_hists(coll="ElectronGood",pos=0),
        **lepton_hists(coll="MuonGood",pos=0),
        **jet_hists(name="jet", coll="JetGood", pos=0),
        **jet_hists(name="jet", coll="JetGood", pos=1),
        **jet_hists(name="jet", coll="JetGood", pos=2),
        **jet_hists(name="jet", coll="JetGood", pos=3),
        **jet_hists(name="jet", coll="JetGood", pos=4),
        **jet_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=0),
        **jet_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=1),
        **jet_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=2),
        **jet_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=3),
        **jet_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=4),
        **jet_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=0),
        **jet_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=1),
        **jet_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=2),
        **jet_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=3),
        **jet_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=4),
        **jet_hists(name="bjet_ParT",coll="BJetParT", pos=0),
        **jet_hists(name="bjet_ParT",coll="BJetParT", pos=1),
        **jet_hists(name="bjet_ParT",coll="BJetParT", pos=2),
        **jet_hists(name="bjet_ParT",coll="BJetParT", pos=3),
        **jet_hists(name="bjet_ParT",coll="BJetParT", pos=4),
        **jet_taggers_hists(name="jet", coll="JetGood", pos=0),
        **jet_taggers_hists(name="jet", coll="JetGood", pos=1),
        **jet_taggers_hists(name="jet", coll="JetGood", pos=2),
        **jet_taggers_hists(name="jet", coll="JetGood", pos=3),
        **jet_taggers_hists(name="jet", coll="JetGood", pos=4),
        **jet_taggers_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=0),
        **jet_taggers_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=1),
        **jet_taggers_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=2),
        **jet_taggers_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=3),
        **jet_taggers_hists(name="bjet_CvBJetParT",coll="CvBJetParT", pos=4),
        **jet_taggers_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=0),
        **jet_taggers_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=1),
        **jet_taggers_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=2),
        **jet_taggers_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=3),
        **jet_taggers_hists(name="bjet_CvLJetParT",coll="CvLJetParT", pos=4),
        **jet_taggers_hists(name="bjet_ParT",coll="BJetParT", pos=0),
        **jet_taggers_hists(name="bjet_ParT",coll="BJetParT", pos=1),
        **jet_taggers_hists(name="bjet_ParT",coll="BJetParT", pos=2),
        **jet_taggers_hists(name="bjet_ParT",coll="BJetParT", pos=3),
        **jet_taggers_hists(name="bjet_ParT",coll="BJetParT", pos=4),
        **met_hists(coll="MET"),
        **met_hists(coll="PuppiMET"),

        "jets_Ht" : HistConf(
            [Axis(coll="events", field="JetGood_Ht", bins=50, start=0, stop=1000, label="Jets $H_T$ [GeV]")]
        ),
        "bjets_ParT_B_L_pt_eta_flav" : btag_sf_hist("BJetGood_ParT_B_L"),
        "bjets_ParT_B_M_pt_eta_flav" : btag_sf_hist("BJetGood_ParT_B_M"),
        "bjets_ParT_B_T_pt_eta_flav" : btag_sf_hist("BJetGood_ParT_B_T"),
        
        "bjets_ParT_CvB_L_pt_eta_flav" : btag_sf_hist("BJetGood_ParT_CvB_L"),
        "bjets_ParT_CvB_M_pt_eta_flav" : btag_sf_hist("BJetGood_ParT_CvB_M"),
        "bjets_ParT_CvB_T_pt_eta_flav" : btag_sf_hist("BJetGood_ParT_CvB_T"),
        
        "bjets_CvL_L_pt_eta_flav" : btag_sf_hist("BJetGood_ParT_CvL_L"),
        "bjets_CvL_M_pt_eta_flav" : btag_sf_hist("BJetGood_ParT_CvL_M"),
        "bjets_CvL_T_pt_eta_flav" : btag_sf_hist("BJetGood_ParT_CvL_T"),
    },
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow_ctag)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
