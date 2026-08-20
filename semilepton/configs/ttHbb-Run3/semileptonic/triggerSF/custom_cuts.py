from collections.abc import Iterable
import custom_cut_functions as cuts_f
from pocket_coffea.lib.cut_definition import Cut

dileptonic_presel= Cut(
    name="dileptonic",
    params={
        "njet": 2,
        "nbjet": 1,
        "pt_leading_lepton": {
            '2022_preEE': 25,
            '2022_postEE': 25,
            '2023_preBPix': 25,
            '2023_postBPix': 25,
            '2024': 25,
        },
        "pt_subleading_lepton": {
            '2022_preEE': 15,
            '2022_postEE': 15,
            '2023_preBPix': 15,
            '2023_postBPix': 15,
            '2024': 15          
        },
        "m_ee_mumu_min": 20.,
        "met": 20,
        "dy_window":{
            "start": 86.,
            "stop": 96.
        }
    },
    function=cuts_f.dileptonic,
)

semileptonic_presel= Cut(
    name="semileptonic",
    params={
        "njet": 4,
        "nbjet": 2,
        "pt_leading_electron": {
            '2022_preEE': 30,
            '2022_postEE': 30,
            '2023_preBPix': 30,
            '2023_postBPix': 30,
            '2024': 30,
        },
        "pt_leading_muon": {
            '2022_preEE': 26,
            '2022_postEE': 26,
            '2023_preBPix': 26,
            '2023_postBPix': 26,
            '2024': 26
        },
        "met": 20,
    },
    function=cuts_f.semileptonic,
)

triggerSF_singlelepton_presel = Cut(
    name="triggerSF_singlelepton",
    params={
        "njet": 4,
        "pt_muon": {
            '2022_preEE': 26, '2022_postEE': 26,
            '2023_preBPix': 26, '2023_postBPix': 26, '2024': 26,
        },
        "pt_electron": {
            '2022_preEE': 30, '2022_postEE': 30,
            '2023_preBPix': 30, '2023_postBPix': 30, '2024': 30,
        },
    },
    function=cuts_f.triggerSF_singlelepton,
)

triggerSF_dilepton_presel = Cut(
    name="triggerSF_dilepton",
    params={
        "njet": 0.,
        "nbjet": 0.,
        "pt_leading_lepton": 25,
        "pt_subleading_lepton": 15,
        "met": 20,
        "m_ee_mumu_min": 20., 
        "dy_window":{
            "start": 86.,
            "stop": 96.
            }
    },
    function=cuts_f.dileptonic,
)
def custom_get_dilepton(selec):
    return Cut(
        name="dilepton_cut",
        params={"selec": selec},
        function=cuts_f.custom_dilepton,
    )

def get_ttB_id(ttBid):
    return Cut(
        name="ttB_cut",
        params={"ttBId": ttBid},
        function=cuts_f.ttB_masks,
    )

def get_nLep_min(nLep):
    return Cut(
        name="nLep_cut",
        params={
            "nLep": nLep
        },
        function=cuts_f.req_nLep_min
    )
