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

semileptonic_SR_tight= Cut(
    name="semileptonic_SR_tight",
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

semileptonic_SR_loose= Cut(
    name="semileptonic_SR_loose",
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
    function=cuts_f.semileptonic_loose,
)

semileptonic_MR_tight= Cut(
    name="semileptonic_MR_tight",
    params={
        "njet": 1,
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

semileptonic_MR_loose= Cut(
    name="semileptonic_MR_loose",
    params={
        "njet": 1,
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
    function=cuts_f.semileptonic_loose,
)

def get_ttB_id(ttBid):
    return Cut(
        name="ttB_cut",
        params={"ttBId": ttBid},
        function=cuts_f.ttB_masks,
    )
