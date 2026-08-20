from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import  get_nObj_eq, get_nObj_min, get_HLTsel, get_nBtagMin, get_nBtagEq, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.weights.common.common import common_weights

import workflow_semileptonic as workflow
from workflow_semileptonic import ttHbb_btagSF_promptMVA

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
                                                  f"{localdir}/params/object_preselection_semilep.yaml",
                                                  f"{localdir}/params/HLT_triggers_SL.yaml",
                                                  update=True)
parameters["run_period"] = "Run3"

# ======================== btag sf and top pt weights ==========================

samples_ttbar = ["TTToLNu2Q","TTTo2L2Nu","TTBBtoLNu2Q_4FS","TTBBto2L2Nu_4FS"]
weight_dict_ttbar = {}
for sample in samples_ttbar:
        weight_dict_ttbar[sample] = {
                "inclusive": ["sf_top_pt"],
            }

# ======================== end btag sf and top pt weights ==========================


cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons":[
            f"{localdir}/datasets_semilep/DATA_EGamma.json",
            f"{localdir}/datasets_semilep/DATA_SingleMuon.json",
            f"{localdir}/datasets_semilep/signal_MC.json",
            f"{localdir}/datasets_semilep/background_MC.json",
            f"{localdir}/datasets_semilep/single_top.json",
            f"{localdir}/datasets_semilep/ttv.json",
            f"{localdir}/datasets_semilep/vv.json",
            f"{localdir}/datasets_semilep/Vjets.json",
            f"{localdir}/datasets_semilep/dyjets.json",
			
		],
        "filter" : {
            "samples": [
                "DATA_EGamma",
                "DATA_SingleMuon",
				"TTH_Hto2B", 
				"TTHtoNon2B",
				"TTTo2L2Nu",
                "TTBBtoLNu2Q_4FS",
                "TTBBto2L2Nu_4FS",
                "TTToLNu2Q",
                "TTV",
                "singleTop",
                "VV",
                "Vjets",  
			],
            "samples_exclude" : [],
            "year": ["2022_preEE", "2022_postEE", "2023_preBPix", "2023_postBPix", "2024"],  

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
            },
            'TTBBtoLNu2Q_4FS'  : {
                'ttB' : [get_ttB_id(ttBid = "ttB")],
			    'ttC' : [get_ttB_id(ttBid = "ttC")],
                'ttLF': [get_ttB_id(ttBid = "ttLF")]
            },
            'TTBBto2L2Nu_4FS'  : {
                'ttB' : [get_ttB_id(ttBid = "ttB")],
			    'ttC' : [get_ttB_id(ttBid = "ttC")],
                'ttLF': [get_ttB_id(ttBid = "ttLF")]
            },
        }
    },

    workflow = ttHbb_btagSF_promptMVA, 
    
    skim = [get_nPVgood(1),
            eventFlags,
            goldenJson,
            get_nObj_min(4, 10., "Jet"),
            get_nBtagMin(2, 10., coll="Jet", wp="M"),
            get_HLTsel(primaryDatasets=["SingleEle", "SingleMuon"],),
        ],

    preselections = [semileptonic_presel, get_JetVetoMap("JetVetoMaps")], # m=4j, m=2b
    categories = {
        "baseline": [passthrough], # >=4j, >=2b
        "4j3b"  : [get_nObj_min(4, coll="JetGood"),get_nBtagMin(3, coll="BJetGood")],
    },

    weights_classes = common_weights + [SF_top_pt],
    weights = {
        "common": {
			"inclusive": ["genWeight", "lumi","XS",
                          "pileup", 
                          "sf_ele_reco", 
                          "sf_ele_promptMVA", 
                          "sf_mu_promptMVA",
                          ],
            "bycategory" : { }
        },
        "bysample": weight_dict_ttbar
    },

    variations = {
        "weights": {
            "common": {
                "inclusive": ["pileup", 
                              "sf_ele_reco", 
                              "sf_ele_promptMVA", 
                              "sf_mu_promptMVA",
                              ],
                "bycategory" : { }
            },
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

        **met_hists(coll="PuppiMET"),

        "jets_Ht" : HistConf(
            [Axis(coll="events", field="JetGood_Ht", bins=50, start=0, stop=1000, label="Jets $H_T$ [GeV]")]
        ),
        "npvsGood" : HistConf(
            [Axis(coll="PV", field="npvsGood", bins=50, start=0, stop=100, label="$NGood_{vertices}$")]
        )
    },
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
cloudpickle.register_pickle_by_value(custom_weights)
