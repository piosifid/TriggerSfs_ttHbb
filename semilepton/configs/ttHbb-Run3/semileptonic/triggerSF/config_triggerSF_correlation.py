from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_min, get_HLTsel, get_nPVgood, goldenJson, eventFlags, get_JetVetoMap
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
            f"{localdir}/datasets_semilep/signal_MC.json",
            f"{localdir}/datasets_semilep/background_MC.json",
            f"{localdir}/datasets_semilep/single_top.json",
            f"{localdir}/datasets_semilep/ttv.json",
            f"{localdir}/datasets_semilep/vv.json",
            f"{localdir}/datasets_semilep/Vjets.json",
        ],
        "filter": {
            "samples": [
           #     "TTH_Hto2B",
           #     "TTHtoNon2B",
                "TTTo2L2Nu",
          #      "TTBBtoLNu2Q_4FS",
                "TTBBto2L2Nu_4FS",
          #      "TTToLNu2Q",
          #      "TTV",
          #      "singleTop",
           #     "VV",
          #      "Vjets",
            ],
            "samples_exclude": [],
            "year": ["2022_preEE", "2022_postEE", "2023_preBPix", "2023_postBPix", "2024"],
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

    # No HLT requirement in skim — MC only, need unbiased denominator
    skim = [
        get_nPVgood(1),
        eventFlags,
        goldenJson,
        get_nObj_min(4, 10., "Jet"),
        get_nLep_min(2),
    ],

    # Same offline preselection as the SF configs
    preselections = [triggerSF_singlelepton_presel, get_JetVetoMap("JetVetoMaps")],

    # Four categories covering all trigger combinations for both alpha_ele and alpha_mu
    categories = {
        # Denominator: no trigger requirement
        "den":            [passthrough],
        # Single trigger firing
        "SingleMuon_fires": [get_HLTsel(primaryDatasets=["SingleMuon"])],
        "SingleEle_fires":  [get_HLTsel(primaryDatasets=["SingleEle"])],
        # Both firing
        "both_fire":      [get_HLTsel(primaryDatasets=["SingleMuon"]),
                           get_HLTsel(primaryDatasets=["SingleEle"])],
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

    # Minimal variables — alpha is a global number, just need yields per category
    variables = {
        **count_hist(name="nJets", coll="JetGood",bins=10, start=2, stop=12),
        **count_hist(name="nBJets", coll="BJetGood",bins=14, start=0, stop=14),
        **count_hist(name="nLeptons", coll="LeptonGood",bins=5, start=0, stop=5),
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
        ),
    },
)

import cloudpickle
cloudpickle.register_pickle_by_value(workflow)
cloudpickle.register_pickle_by_value(custom_cut_functions)
cloudpickle.register_pickle_by_value(custom_cuts)
cloudpickle.register_pickle_by_value(custom_weights)