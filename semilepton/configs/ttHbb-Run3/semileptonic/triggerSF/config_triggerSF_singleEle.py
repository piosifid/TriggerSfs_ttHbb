from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_min, get_HLTsel, get_nBtagMin, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.parameters.histograms import *
from pocket_coffea.lib.weights.common.common import common_weights

import workflow_dileptonic as workflow
from workflow_dileptonic import ttHbb_btagSF_promptMVA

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

cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons": [
            f"{localdir}/datasets_semilep/DATA_SingleMuon.json",
            f"{localdir}/datasets_semilep/signal_MC.json",
            f"{localdir}/datasets_semilep/background_MC.json",
            f"{localdir}/datasets_semilep/single_top.json",
            f"{localdir}/datasets_semilep/ttv.json",
            f"{localdir}/datasets_semilep/vv.json",
            f"{localdir}/datasets_semilep/Vjets.json",
        ],
        "filter": {
            "samples": [
                "DATA_SingleMuon",
               # "TTH_Hto2B",
               # "TTHtoNon2B",
              # "TTTo2L2Nu",
                "TTBBtoLNu2Q_4FS",
              #  "TTBBto2L2Nu_4FS",
                "TTToLNu2Q",
             #   "TTV",
              #  "singleTop",
             #   "VV",
             #   "Vjets",
            ],
            "samples_exclude": [],
            "year": [#"2022_preEE", "2022_postEE", "2023_preBPix", "2023_postBPix",
                "2024"],
        },
        "subsamples": {
            'TTToLNu2Q': {
                'ttB': [get_ttB_id(ttBid="ttB")],
                'ttC': [get_ttB_id(ttBid="ttC")],
                'ttLF': [get_ttB_id(ttBid="ttLF")],
            },
            'TTTo2L2Nu': {
                'ttB': [get_ttB_id(ttBid="ttB")],
                'ttC': [get_ttB_id(ttBid="ttC")],
                'ttLF': [get_ttB_id(ttBid="ttLF")],
            },
            'TTBBtoLNu2Q_4FS': {
                'ttB': [get_ttB_id(ttBid="ttB")],
                'ttC': [get_ttB_id(ttBid="ttC")],
                'ttLF': [get_ttB_id(ttBid="ttLF")],
            },
            'TTBBto2L2Nu_4FS': {
                'ttB': [get_ttB_id(ttBid="ttB")],
                'ttC': [get_ttB_id(ttBid="ttC")],
                'ttLF': [get_ttB_id(ttBid="ttLF")],
            },
        },
    },

    workflow = ttHbb_btagSF_promptMVA,
    workflow_options = {
        "eras": ["C", "D", "E", "F", "G", "H", "I"] #2024
    },

    # Skim: require the reference trigger (SingleMuon = tag) to fire
    skim = [
        get_nPVgood(1),
        eventFlags,
        goldenJson,
        get_nObj_min(4, 10., "Jet"),
        get_nLep_min(2),
        get_HLTsel(primaryDatasets=["SingleMuon"]),
    ],

    # Preselection: 1 tight muon + 1 tight electron + >=4 jets, no extra leptons
    preselections = [triggerSF_singlelepton_presel, get_JetVetoMap("JetVetoMaps")],

    # Categories: probe trigger (SingleEle = Ele30_WPTight_Gsf) passes or fails
    categories = {
        "SingleEle_pass": [get_HLTsel(primaryDatasets=["SingleEle"])],
        "SingleEle_fail": [get_HLTsel(primaryDatasets=["SingleEle"], invert=True)],
    },

    weights_classes = common_weights,
    weights = {
        "common": {
            "inclusive": [
                "genWeight", "lumi", "XS",
                "pileup",
                "sf_ele_reco",
                "sf_ele_promptMVA",
                "sf_mu_promptMVA",
            ],
            "bycategory": {},
        },
    },

    variations = {
        "weights": {
            "common": {
                "inclusive": [
                    "pileup",
                    "sf_ele_reco",
                    "sf_ele_promptMVA",
                    "sf_mu_promptMVA",
                ],
                "bycategory": {},
            },
        },
        "shape": {
            "common": {
                "inclusive": []
            }
        },
    },

    variables = {
    **count_hist(name="nJets", coll="JetGood", bins=10, start=2, stop=12),
    **count_hist(name="nBJets", coll="BJetGood", bins=14, start=0, stop=14),
    **count_hist(name="nLeptons", coll="LeptonGood", bins=3, start=0, stop=3),
    **lepton_hists(coll="LeptonGood", pos=0),
    **lepton_hists(coll="ElectronGood", pos=0),
    **lepton_hists(coll="MuonGood", pos=0),
    **jet_hists(name="jet", coll="JetGood", pos=0),
    **met_hists(coll="PuppiMET"),

    # HT — coarse, 4 bins
    "jets_Ht": HistConf([
        Axis(coll="events", field="JetGood_Ht", bins=4, start=0, stop=1000,
             label="Jets $H_T$ [GeV]")
    ]),

    # Primary vertices
    "npvsGood": HistConf([
        Axis(coll="PV", field="npvsGood", bins=50, start=0, stop=100,
             label="$N_{good vertices}$")
    ]),

    # 1D electron supercluster eta (signed, gap-excluding edges)
    "ElectronGood_etaSC": HistConf([
        Axis(coll="ElectronGood", field="etaSC", pos=0, type="variable",
             bins=[-2.5, -2.0, -1.566, -1.4442, -1.0, -0.5, 0.0, 0.5, 1.0, 1.4442, 1.566, 2.0, 2.5],
             label="Electron supercluster $\eta$", lim=(-2.5, 2.5)),
    ]),

    # 1D muon eta (signed, custom binning for SF)
    "MuonGood_eta_custom": HistConf([
        Axis(coll="MuonGood", field="eta", pos=0, type="variable",
             bins=[-2.4, -2.1, -1.6, -1.2, -0.9, -0.4, 0.0, 0.4, 0.9, 1.2, 1.6, 2.1, 2.4],
             label="Muon $\eta$", lim=(-2.4, 2.4)),
    ]),

    # 1D muon |eta|
    "MuonGood_abseta": HistConf([
        Axis(coll="MuonGood", field="eta", pos=0, type="variable",
             transform="abs",
             bins=[0.0, 0.4, 0.9, 1.2, 1.6, 2.1, 2.4],
             label="Muon $|\eta|$", lim=(0, 2.4)),
    ]),

    # ====== 2D SF histograms — Electron pT x supercluster eta ======
    "electron_pt_etaSC_ANbinning": HistConf([
        Axis(coll="ElectronGood", field="pt", pos=0, type="variable",
             bins=[30, 40, 50, 70, 100, 200, 500],
             label="Electron $p_{T}$ [GeV]", lim=(30, 500)),
        Axis(coll="ElectronGood", field="etaSC", pos=0, type="variable",
             bins=[-2.5, -2.0, -1.566, -1.4442, -1.0, -0.5, 0.0, 0.5, 1.0, 1.4442, 1.566, 2.0, 2.5],
             label="Electron supercluster $\eta$", lim=(-2.5, 2.5)),
    ]),
    "electron_pt_etaSC_fine": HistConf([
        Axis(coll="ElectronGood", field="pt", pos=0, type="variable",
             bins=[30, 40, 50, 60, 80, 100, 150, 200],
             label="Electron $p_{T}$ [GeV]", lim=(30, 200)),
        Axis(coll="ElectronGood", field="etaSC", pos=0, type="variable",
             bins=[-2.5, -2.0, -1.566, -1.4442, -1.0, -0.5, 0.0, 0.5, 1.0, 1.4442, 1.566, 2.0, 2.5],
             label="Electron supercluster $\eta$", lim=(-2.5, 2.5)),
    ]),

    # ====== 2D SF histograms — Muon pT x signed eta ======
    "muon_pt_eta_ANbinning": HistConf([
        Axis(coll="MuonGood", field="pt", pos=0, type="variable",
             bins=[26, 40, 50, 70, 100, 200, 500],
             label="Muon $p_{T}$ [GeV]", lim=(26, 500)),
        Axis(coll="MuonGood", field="eta", pos=0, type="variable",
             bins=[-2.4, -2.1, -1.6, -1.2, -0.9, -0.4, 0.0, 0.4, 0.9, 1.2, 1.6, 2.1, 2.4],
             label="Muon $\eta$", lim=(-2.4, 2.4)),
    ]),
    "muon_pt_eta_fine": HistConf([
        Axis(coll="MuonGood", field="pt", pos=0, type="variable",
             bins=[26, 35, 40, 50, 60, 80, 100, 150, 200],
             label="Muon $p_{T}$ [GeV]", lim=(26, 200)),
        Axis(coll="MuonGood", field="eta", pos=0, type="variable",
             bins=[-2.4, -2.1, -1.6, -1.2, -0.9, -0.4, 0.0, 0.4, 0.9, 1.2, 1.6, 2.1, 2.4],
             label="Muon $\eta$", lim=(-2.4, 2.4)),
    ]),

    # ====== 2D SF histograms — Muon pT x |eta| ======
    "muon_pt_abseta_ANbinning": HistConf([
        Axis(coll="MuonGood", field="pt", pos=0, type="variable",
             bins=[26, 40, 50, 70, 100, 200, 500],
             label="Muon $p_{T}$ [GeV]", lim=(26, 500)),
        Axis(coll="MuonGood", field="eta", pos=0, type="variable",
             transform="abs",
             bins=[0.0, 0.4, 0.9, 1.2, 1.6, 2.1, 2.4],
             label="Muon $|\eta|$", lim=(0, 2.4)),
    ]),
    "muon_pt_abseta_fine": HistConf([
        Axis(coll="MuonGood", field="pt", pos=0, type="variable",
             bins=[26, 35, 40, 50, 60, 80, 100, 150, 200],
             label="Muon $p_{T}$ [GeV]", lim=(26, 200)),
        Axis(coll="MuonGood", field="eta", pos=0, type="variable",
             transform="abs",
             bins=[0.0, 0.4, 0.9, 1.2, 1.6, 2.1, 2.4],
             label="Muon $|\eta|$", lim=(0, 2.4)),
    ]),
},
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
cloudpickle.register_pickle_by_value(custom_weights)