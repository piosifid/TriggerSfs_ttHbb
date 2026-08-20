from collections.abc import Iterable
import common_config.common_cuts.custom_cut_functions as cuts_f
from pocket_coffea.lib.cut_definition import Cut

dileptonic_presel = Cut(
    name="dileptonic",
    params={
        "njet": 2,
        "nbjet": 1,
        "pt_leading_lepton": 25,
        "pt_subleading_lepton": 15,
        "met": 40,
        "m_ee_mumu_min": 20., 
        "dy_window":{
            "start": 76.,
            "stop": 106.
            }
    },
    function=cuts_f.dileptonic,
)

dileptonic_presel_victor = Cut(
    name="dileptonic",
    params={
        "njet": 4,
        "nbjet": 0,
        "pt_leading_lepton": 25,
        "pt_subleading_lepton": 15,
        "met": 0,
        "m_ee_mumu_min": 20., 
        "dy_window":{
            "start": 86.,
            "stop": 96.
            }
    },
    function=cuts_f.dileptonic,
)


dileptonic_presel_3j1b = Cut(
    name="dileptonic",
    params={
        "njet": 3,
        "nbjet": 1,
        "pt_leading_lepton": 25,
        "pt_subleading_lepton": 15,
        "met": 0,
        "m_ee_mumu_min": 20., 
        "dy_window":{
            "start": 86.,
            "stop": 96.
            }
    },
    function=cuts_f.dileptonic,
)
dileptonic_presel_3j3b = Cut(
    name="dileptonic",
    params={
        "njet": 3,
        "nbjet": 3,
        "pt_leading_lepton": 25,
        "pt_subleading_lepton": 15,
        "met": 0,
        "m_ee_mumu_min": 20., 
        "dy_window":{
            "start": 86.,
            "stop": 96.
            }
    },
    function=cuts_f.dileptonic,
)


def get_2Lep_pt(objField, pt_leading_lepton, pt_subleading_lepton):
    return Cut(
        name="dilepton_cut",
        params={
            "objField": objField,
            "pt_leading_lepton": pt_leading_lepton,
            "pt_subleading_lepton": pt_subleading_lepton
        },
        function=cuts_f.req_2lep_with_pt
    )

def get_nLep_min(nLep):
    return Cut(
        name="nLep_cut",
        params={
            "nLep": nLep
        },
        function=cuts_f.req_nLep_min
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


def get_tt_subProc(ttBid):
    return Cut(
        name="ttB_cut",
        params={"ttBId": ttBid},
        function=cuts_f.ttJets_mask,
    )
