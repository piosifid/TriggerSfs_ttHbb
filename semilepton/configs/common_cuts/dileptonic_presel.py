from collections.abc import Iterable
import common_config.common_cuts.dileptonic_presel_functions as cuts_f
from pocket_coffea.lib.cut_definition import Cut


################ standard dileptonic preselections
def dileptonic_presel_standard(njet=2, nbjet=1):
    return Cut(
    name="dileptonic",
    params={
        "njet": njet,
        "nbjet": nbjet,
        # "pt_leading_lepton": 0,
        # "pt_subleading_lepton": 0,
        "pt_leading_lepton": 25,
        "pt_subleading_lepton": 15,
        # "met": 0,
        "m_ee_mumu_min": 20., 
        "dy_window":{
            "start": 86.,
            "stop": 96.
            }
    },
    function=cuts_f.dileptonic,
)
################### dileptonic preselections for SPANet
def dileptonic_presel_spanet(njet=2, nbjet=1):
    return Cut(
    name="dileptonic",
    params={
        "njet": njet,
        "nbjet": nbjet,
        "pt_leading_lepton": 25,
        "pt_subleading_lepton": 15,
        "m_ee_mumu_min": 20., 
    },
    function=cuts_f.dileptonic,
)
#################### Old baseline selection including DY cuts
def dileptonic_presel_DYcuts(njet=2, nbjet=1):
    return Cut(
    name="dileptonic",
    params={
        "njet": njet,
        "nbjet": nbjet,
        # "pt_leading_lepton": 0,
        # "pt_subleading_lepton": 0,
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


##################### custom selections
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

def get_tt_subProc(ttBid):
    return Cut(
        name="ttB_cut",
        params={"ttBId": ttBid},
        function=cuts_f.ttJets_mask,
    )
