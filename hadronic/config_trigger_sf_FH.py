from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_eq, get_nObj_min, get_HLTsel, get_nBtagMin, get_nBtagEq, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common import common
from pocket_coffea.lib.weights.common.common import common_weights

import tthbb_fh.workflows.workflow as workflow
from tthbb_fh.workflows.workflow import ttHbbFullyHadronicProcessor

import tthbb_fh.lib.cuts.custom_cut_functions as custom_cut_functions
import tthbb_fh.lib.cuts.custom_cuts as custom_cuts
from tthbb_fh.lib.cuts.custom_cut_functions import *
from tthbb_fh.lib.cuts.custom_cuts import fullyhadronic_triggerSF_presel, fullyhadronic_triggerSF_presel_7jet
from tthbb_fh.lib.cuts.custom_cuts import had_lhe, get_ttB_id
import tthbb_fh.lib.weights.custom_weights as custom_weights
from tthbb_fh.lib.weights.custom_weights import *

import os
localdir = os.path.dirname(os.path.abspath(__file__))

# Loading default parameters
from pocket_coffea.parameters import defaults
default_parameters = defaults.get_default_parameters()
defaults.register_configuration_dir("config_dir", localdir+"/params")

parameters = defaults.merge_parameters_from_files(default_parameters,
                                                  f"{localdir}/params/object_preselection_SL.yaml",
                                                  f"{localdir}/params/triggers_forSFs.yaml",
                                                  f"{localdir}/params/btagging.yaml",
                                                  f"{localdir}/params/plotting_style.yaml",
                                                  f"{localdir}/params/variations.yaml",
                                                  update=True)
parameters["run_period"] = "Run3"
year = "2024"

# Binning for the main 2D SF histogram
j6_pt_bins = [40, 45, 50, 60, 70, 120, 2000]
ht_bins    = [500, 550, 600, 700, 800, 1000, 1500, 5000]

categories_dict = {
    # --- Main pass/fail ---
    "FH_pass": [
        fullyhadronic_triggerSF_presel,
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"]),
    ],
    "FH_fail": [
        fullyhadronic_triggerSF_presel,
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"], invert=True),
    ],
    # --- 7 jet pass/fail ---
    "FH_7jet_pass": [
        fullyhadronic_triggerSF_presel_7jet,
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"]),
    ],
    "FH_7jet_fail": [
        fullyhadronic_triggerSF_presel_7jet,
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"], invert=True),
    ],
    # --- nBjets == 1 ---
    "FH_1b_pass": [
        fullyhadronic_triggerSF_presel,
        get_nBtagEq(1, coll="BJetGood"),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"]),
    ],
    "FH_1b_fail": [
        fullyhadronic_triggerSF_presel,
        get_nBtagEq(1, coll="BJetGood"),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"], invert=True),
    ],
    # --- nBjets == 2 ---
    "FH_2b_pass": [
        fullyhadronic_triggerSF_presel,
        get_nBtagEq(2, coll="BJetGood"),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"]),
    ],
    "FH_2b_fail": [
        fullyhadronic_triggerSF_presel,
        get_nBtagEq(2, coll="BJetGood"),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"], invert=True),
    ],
    # --- nBjets == 3 ---
    "FH_3b_pass": [
        fullyhadronic_triggerSF_presel,
        get_nBtagEq(3, coll="BJetGood"),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"]),
    ],
    "FH_3b_fail": [
        fullyhadronic_triggerSF_presel,
        get_nBtagEq(3, coll="BJetGood"),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"], invert=True),
    ],
    # --- nBjets >= 4 ---
    "FH_4b_pass": [
        fullyhadronic_triggerSF_presel,
        get_nBtagMin(4, coll="BJetGood"),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"]),
    ],
    "FH_4b_fail": [
        fullyhadronic_triggerSF_presel,
        get_nBtagMin(4, coll="BJetGood"),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
        get_HLTsel(primaryDatasets=["JetMET0", "JetMET1", "ParkingHH"], invert=True),
    ],
    "inclusive": [passthrough],
}

cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons": [
            f"{localdir}/datasets/trigger_sf/MC_singletop.json",
            f"{localdir}/datasets/trigger_sf/MC_ttbar_5FS.json",
            f"{localdir}/datasets/trigger_sf/MC_ttv.json",       
            f"{localdir}/datasets/trigger_sf/MC_vjets.json",
            f"{localdir}/datasets/trigger_sf/MC_vv.json",
            f"{localdir}/datasets/trigger_sf/Run3_DATA_2024.json",
            f"{localdir}/datasets/trigger_sf/MC_ttbar_4FS.json",
          #  f"{localdir}/datasets/trigger_sf/MC_ttbar_5FS.json",
        ],
        "filter": {
            "samples": [
               "TTToLNu2Q",
            #   "TTBBtoLNu2Q_4FS",
             #   "singleTop",
             #   "Vjets",
             #   "VV",
             #   "TTV",
            #    "TTBBto2L2Nu_4FS",
             #   "TTTo2L2Nu",      
                "DATA_Muon"
            ],
            "samples_exclude": [],
            "year": [year],
            },
         "subsamples": {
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
    

    workflow = ttHbbFullyHadronicProcessor,
    workflow_options = {
        "eras": ["C", "D", "E", "F", "G", "H", "I"] #2024
    },

    skim = [
        get_nPVgood(1),
        eventFlags,
        goldenJson,
        get_nObj_min(4, 20., coll="Jet"),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
    ],

    preselections = [fullyhadronic_triggerSF_presel, get_nObj_eq(1, 15.0, "MuonGood")],

    categories = categories_dict,

    weights_classes = common_weights, 
    weights = {
        "common": {
            "inclusive": [
                "genWeight",
                "lumi",
                "XS",
                "pileup",
                "sf_mu_id",
                "sf_mu_iso",

            ],
            "bycategory": {}
        },
        "bysample": {}
    },

    variations = {
    "weights": {
        "common": {
            "inclusive": [],
            "bycategory": {}
        },
        "bysample": {
            "TTToLNu2Q": {
                "inclusive": [],
            },
        }
    },
    "shape": {
        "common": {
            "inclusive": ["jet_calibration"]
        }
    }
},

    variables = {
        # --- 1D: Muon ---
        "MuonGood_pt_1": HistConf(
            [
                Axis(coll="MuonGood", field="pt", pos=0, type="variable",
                     bins=[25, 30, 40, 60, 80, 100, 200],
                     label="Leading Muon $p_{T}$ [GeV]",
                     lim=(25, 200))
            ]
        ),
        "MuonGood_eta_1": HistConf(
            [
                Axis(coll="MuonGood", field="eta", pos=0, type="variable",
                     bins=[-2.4, -1.8, -1.2, -0.6, 0.0, 0.6, 1.2, 1.8, 2.4],
                     label="Leading Muon $\\eta$",
                     lim=(-2.4, 2.4))
            ]
        ),
        "jets_Ht" : HistConf(
            [Axis(coll="events", field="JetGood_Ht", bins=50, start=0, stop=1000, label="Jets $H_T$ [GeV]")]
        ),
        "npvsGood" : HistConf(
            [Axis(coll="PV", field="npvsGood", bins=50, start=0, stop=100, label="$NGood_{vertices}$")]
        ),
        # --- 1D: Jets ---
        **count_hist(name="nJets", coll="JetGood", bins=10, start=5, stop=15),
        **count_hist(name="nBJets", coll="BJetGood", bins=10, start=0, stop=10),
        **count_hist(name="nMuons", coll="MuonGood",bins=3, start=0, stop=3),
        **count_hist(name="nElectrons", coll="ElectronGood",bins=3, start=0, stop=3),
        **count_hist(name="nLeptons", coll="LeptonGood",bins=3, start=0, stop=5),
        "JetGood_pt_1": HistConf(
            [
                Axis(coll="JetGood", field="pt", pos=0, type="variable",
                     bins=j6_pt_bins,
                     label="Leading Jet $p_{T}$ [GeV]",
                     lim=(25, 300))
            ]
        ),
        "JetGood_pt": HistConf(
            [
                Axis(coll="JetGood", field="pt", type="variable",
                     bins=[25, 40, 60, 80, 100, 150, 200, 300, 500, 800, 1200, 1600, 2000],
                     label="Jet $p_{T}$ [GeV]",
                     lim=(25, 300))
            ]
        ),
        "JetGood_pt_2": HistConf(
            [
                Axis(coll="JetGood", field="pt", pos=1, type="variable",
                     bins=j6_pt_bins,
                     label="2nd Jet $p_{T}$ [GeV]",
                     lim=(40, 2000))
            ]
        ),
        "JetGood_pt_3": HistConf(
            [
                Axis(coll="JetGood", field="pt", pos=2, type="variable",
                     bins=j6_pt_bins,
                     label="3rd Jet $p_{T}$ [GeV]",
                     lim=(40, 2000))
            ]
        ),
        "JetGood_pt_4": HistConf(
            [
                Axis(coll="JetGood", field="pt", pos=3, type="variable",
                     bins=j6_pt_bins,
                     label="4th Jet $p_{T}$ [GeV]",
                     lim=(40, 2000))
            ]
        ),
        "JetGood_pt_5": HistConf(
            [
                Axis(coll="JetGood", field="pt", pos=4, type="variable",
                     bins=j6_pt_bins,
                     label="5th Jet $p_{T}$ [GeV]",
                     lim=(40, 2000))
            ]
        ),
        "JetGood_pt_6": HistConf(
            [
                Axis(coll="JetGood", field="pt", pos=5, type="variable",
                     bins=j6_pt_bins,
                     label="6th Jet $p_{T}$ [GeV]",
                     lim=(40, 2000))
            ]
        ),
        "JetGood_eta_1": HistConf(
            [
                Axis(coll="JetGood", field="eta", pos=0, type="variable",
                     bins=[-2.4, -1.8, -1.2, -0.6, 0.0, 0.6, 1.2, 1.8, 2.4],
                     label="Leading Jet $\\eta$",
                     lim=(-2.4, 2.4))
            ]
        ),
        "JetGood_eta_6": HistConf(
            [
                Axis(coll="JetGood", field="eta", pos=5, type="variable",
                     bins=[-2.4, -1.8, -1.2, -0.6, 0.0, 0.6, 1.2, 1.8, 2.4],
                     label="6th Jet $\\eta$",
                     lim=(-2.4, 2.4))
            ]
        ),
        # --- 1D: HT ---
        "JetGood_Ht": HistConf(
            [
                Axis(coll="events", field="JetGood_Ht", type="variable",
                     bins=ht_bins,
                     label="$H_{T}$ [GeV]",
                     lim=(500, 5000))
            ]
        ),
        # --- 1D: NPV ---
        "NPV": HistConf(
            [
                Axis(coll="PV", field="npvsGood",
                     bins=50, start=0, stop=100,
                     label="$N_{PV}$")
            ]
        ),
        # --- 2D: main SF histogram: pT(j6) vs HT ---
        "j6pt_vs_HT": HistConf(
            [  
             Axis(coll="events", field="JetGood_Ht", type="variable",
                     bins=ht_bins,
                     label="$H_{T}$ [GeV]",
                     lim=(500, 5000)),
                Axis(coll="JetGood", field="pt", pos=5, type="variable",
                     bins=j6_pt_bins,
                     label="6th Jet $p_{T}$ [GeV]",
                     lim=(40, 2000)),
                
            ]
        ),
        # --- 2D: nJets vs HT ---
        "nJets_vs_HT": HistConf(
            [
                Axis(coll="events", field="JetGood_Ht", type="variable",
                     bins=ht_bins,
                     label="$H_{T}$ [GeV]",
                     lim=(500, 5000)),
                Axis(coll="JetGood", field="pt", pos=0, type="variable",
                     bins=[6, 7, 8, 9, 10, 15],
                     label="$N_{jets}$",
                     lim=(6, 15)),
                
            ]
        ),
        # --- 2D: nBJets vs HT ---
        "nBJets_vs_HT": HistConf(
            [
                Axis(coll="events", field="JetGood_Ht", type="variable",
                     bins=ht_bins,
                     label="$H_{T}$ [GeV]",
                     lim=(500, 5000)),
                Axis(coll="BJetGood", field="pt", pos=0, type="variable",
                     bins=[2, 3, 4, 5, 8],
                     label="$N_{bjets}$",
                     lim=(2, 8)),
                
            ]
        ),
    },
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
cloudpickle.register_pickle_by_value(custom_weights)
