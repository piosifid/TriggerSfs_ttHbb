from collections.abc import Iterable
import awkward as ak
from pocket_coffea.lib.cut_definition import Cut
from . import custom_cut_functions as cuts_f


semileptonic_presel_nobtag = Cut(
    name="semileptonic_nobtag",
    params={
        "njet": 3,
        "nbjet": 0,
        "pt_leading_electron": {
            '2022_preEE': 29,
            '2022_postEE': 29,
            '2023_preBPix': 29,
            '2023_postBPix': 29,
        },
        "pt_leading_muon": {
            '2022_preEE': 26,
            '2022_postEE': 26,
            '2023_preBPix': 26,
            '2023_postBPix': 26,
        },
        "met": 20,
    },
    function=cuts_f.semileptonic,
)

semileptonic_presel= Cut(
    name="semileptonic_nobtag",
    params={
        "njet": 3,
        "nbjet": 1,
        "pt_leading_electron": {
            '2022_preEE': 29,
            '2022_postEE': 29,
            '2023_preBPix': 29,
            '2023_postBPix': 29,
        },
        "pt_leading_muon": {
            '2022_preEE': 26,
            '2022_postEE': 26,
            '2023_preBPix': 26,
            '2023_postBPix': 26,
        },
        "met": 20,
    },
    function=cuts_f.semileptonic,
)

fullyhadronic_presel_6jet_nobtag = Cut(
    name="fullyhadronic_nobtag",
    params={
        "njet": 6,
        "nbjet": 0,
        "ht": 500,
        "jet_6_pt_min": 40,
    },
    function=cuts_f.fullyhadronic,
)

fullyhadronic_presel_nobtag = Cut(
    name="fullyhadronic_nobtag",
    params={
        "njet": 7,
        "nbjet": 0,
        "ht": 500,
        "jet_6_pt_min": 40,
    },
    function=cuts_f.fullyhadronic,
)

fullyhadronic_presel_6jet= Cut(
    name="fullyhadronic",
    params={
        "njet": 6,
        "nbjet": 1,
        "ht": 500,
        "jet_6_pt_min": 40,
    },
    function=cuts_f.fullyhadronic,
)

fullyhadronic_presel= Cut(
    name="fullyhadronic",
    params={
        "njet": 7,
        "nbjet": 1,
        "ht": 500,
        "jet_6_pt_min": 40,
    },
    function=cuts_f.fullyhadronic,
)

fullyhadronic_triggerSF_presel = Cut(
    name="fullyhadronic_triggerSF",
    params={
        "njet": 6,
        "nbjet": 1,
        "ht": 500,
        "pt_sixth_jet": 40,
        "pt_leading_muon": {
            '2022_preEE': 25,
            '2022_postEE': 25,
            '2023_preBPix': 25,
            '2023_postBPix': 25,
            '2024': 25,
        },
    },
    function=cuts_f.fullyhadronic_triggerSF,
)

fullyhadronic_triggerSF_presel_7jet = Cut(
    name="fullyhadronic_triggerSF_7jet",
    params={
        "njet": 7,
        "nbjet": 1,
        "ht": 500,
        "pt_sixth_jet": 40,
        "pt_leading_muon": {
            '2022_preEE': 25,
            '2022_postEE': 25,
            '2023_preBPix': 25,
            '2023_postBPix': 25,
            '2024': 25,
        },
    },
    function=cuts_f.fullyhadronic_triggerSF,
)

def get_ttB_id(ttBid):
    return Cut(
        name="ttB_cut",
        params={"ttBId": ttBid},
        function=cuts_f.ttB_masks,
    )


had_lhe = Cut(
    name="had_lhe",
    params={},
    function=lambda events, params, **kwargs:  ak.sum( (abs(events.LHEPart.pdgId) >=11)&(abs(events.LHEPart.pdgId) <17), axis=1)==0
)

def get_tthbb_min(tthbb_wp, name=None):
    if name == None:
        name = f"spanet_tthbb_min_tthbb_{tthbb_wp}"
    return Cut(name=name, params={"tthbb_wp" : tthbb_wp}, function=cuts_f.spanet_tthbb_min)

