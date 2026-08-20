from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_min, get_nObj_eq, get_HLTsel, get_nBtagMin
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *

import workflow
from workflow import TriggerProcessor

import cuts
from cuts import *
import os
localdir = os.path.dirname(os.path.abspath(__file__))

# Loading default parameters
from pocket_coffea.parameters import defaults
default_parameters = defaults.get_default_parameters()
defaults.register_configuration_dir("config_dir", localdir+"/params")

parameters = defaults.merge_parameters_from_files(default_parameters,
                                                  f"{localdir}/params/triggers.yaml",
                                                  f"{localdir}/params/general_params.yaml",
                                                  update=True)


cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons": [f"{localdir}/ttHbb_2024_dataset_replicas.json"],
        "filter" : {
            "samples": ["ttHTobb"],
            "samples_exclude" : [],
            "year": ["2024"]
        }
    },

    workflow = TriggerProcessor,
    workflow_options = {},
    
    skim = [get_nObj_min(4, 20., coll="Jet")], 
    
    preselections = [], # 15 GeV veto lepton
    categories = {
  
        "inclusive": [had_lhe],
        "HLT_6jet1bPnet": [had_lhe, get_HLTsel(["6jet_1b_pnet"])],
        "HLT_6jet2bPnet": [had_lhe, get_HLTsel(["6jet_2b_pnet"])],
        "HLT_4jet3bDcsv": [had_lhe, get_HLTsel(["4jet_3b_dcsv"])],
        "HLT_4jet2bPnet": [had_lhe, get_HLTsel(["4jet_2b_pnet"])],

        "offline_nobtag": [had_lhe,
                           get_nObj_eq(0,coll="LeptonGood"),
                           get_nObj_min(6, 30., coll="JetGood"),
                           getMinHTcut(500.) ],
        "offline_nobtag_HLT_6jet1bPnet": [had_lhe,
                                   get_HLTsel(["6jet_1b_pnet"]),
                                   get_nObj_eq(0,coll="LeptonGood"),
                                   get_nObj_min(6, 30., coll="JetGood"),
                                   getMinHTcut(500.) ],
        "offline_nobtag_HLT_6jet2bPnet": [had_lhe,
                                      get_HLTsel(["6jet_2b_pnet"]),
                                        get_nObj_eq(0,coll="LeptonGood"),
                                        get_nObj_min(6, 30., coll="JetGood"),
                                        getMinHTcut(500.) ],
        "offline_nobtag_HLT_4jet3bDcsv": [had_lhe,
                                        get_HLTsel(["4jet_3b_dcsv"]),
                                        get_nObj_eq(0,coll="LeptonGood"),
                                        get_nObj_min(6, 30., coll="JetGood"),
                                        getMinHTcut(500.) ],
        "offline_nobtag_HLT_4jet2bPnet": [had_lhe,
                                        get_HLTsel(["4jet_2b_pnet"]),
                                        get_nObj_eq(0,coll="LeptonGood"),
                                        get_nObj_min(6, 30., coll="JetGood"),
                                        getMinHTcut(500.) ],
        "offline" : [had_lhe,
                        get_nObj_eq(0,coll="LeptonGood"),
                        get_nObj_min(6, 30., coll="JetGood"),
                        get_nObj_min(2, coll="BJetGood"),
                        getMinHTcut(500.) ],
        "offline_HLT_6jet1bPnet" : [had_lhe,
                        get_HLTsel(["6jet_1b_pnet"]),
                        get_nObj_eq(0,coll="LeptonGood"),
                        get_nObj_min(6, 30., coll="JetGood"),
                        get_nObj_min(2, coll="BJetGood"),
                        getMinHTcut(500.) ],
        "offline_HLT_6jet2bPnet" : [had_lhe,
                        get_HLTsel(["6jet_2b_pnet"]),
                        get_nObj_eq(0,coll="LeptonGood"),
                        get_nObj_min(6, 30., coll="JetGood"),
                        get_nObj_min(2, coll="BJetGood"),
                        getMinHTcut(500.) ],
        "offline_HLT_4jet3bDcsv" : [had_lhe,
                        get_HLTsel(["4jet_3b_dcsv"]),
                        get_nObj_eq(0,coll="LeptonGood"),
                        get_nObj_min(6, 30., coll="JetGood"),
                        get_nObj_min(2, coll="BJetGood"),
                        getMinHTcut(500.) ],
        "offline_HLT_4jet2bPnet" : [had_lhe,
                        get_HLTsel(["4jet_2b_pnet"]),
                        get_nObj_eq(0,coll="LeptonGood"),
                        get_nObj_min(6, 30., coll="JetGood"),
                        get_nObj_min(2, coll="BJetGood"),
                        getMinHTcut(500.) ]

    },
    

    weights= {
        "common": {
            "inclusive": [
                "genWeight", "lumi","XS",
            ],
            "bycategory": {},
        },
        "bysample": {},
    },
    variations = {
        "weights": {"common": {"inclusive": [], "bycategory": {}},
                    "bysample": {}},
    },

    variables = {
        "higgs_pt": HistConf([
            Axis(coll="higgs", field="pt",
                 bins=30, start=0, stop=400, label="Higgs $p_T$")
        ]),
        "HT": HistConf([
            Axis(coll="LHE", field="HT",
                 bins=40, start=0, stop=1500, label="$H_T$")
        ]),
        #get count histograms
        **count_hist(name="nJets", coll="JetGood",bins=10, start=2, stop=12),
        **count_hist(name="nBJets", coll="BJetGood",bins=8, start=0, stop=8),
    }

)



import cloudpickle
cloudpickle.register_pickle_by_value(workflow)
cloudpickle.register_pickle_by_value(cuts)


    
