from collections.abc import Iterable
import custom_cut_functions as cuts_f
from pocket_coffea.lib.cut_definition import Cut

semileptonic_presel_nobtag = Cut(
    name="semileptonic_nobtag",
    params={
        "njet": 4,
        "nbjet": 0,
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

semileptonic_presel= Cut(
    name="semileptonic_nobtag",
    params={
        "njet": 4,
        "nbjet": 1,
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

def get_ttB_id(ttBid):
    return Cut(
        name="ttB_cut",
        params={"ttBId": ttBid},
        function=cuts_f.ttB_masks,
    )
