from collections.abc import Iterable
import custom_cut_functions as cuts_f
from pocket_coffea.lib.cut_definition import Cut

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

semileptonic_presel_2b= Cut(
    name="semileptonic_nobtag",
    params={
        "njet": 4,
        "nbjet": 2,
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

def get_ttB_id(ttBid):
    return Cut(
        name="ttB_cut",
        params={"ttBId": ttBid},
        function=cuts_f.ttB_masks,
    )
