import awkward as ak
import custom_cut_functions as cuts_f
from pocket_coffea.lib.cut_definition import Cut

semilep_lhe_notau = Cut(
    name="semilep_lhe_notau",
    params={},
    function=lambda events, params, **kwargs: (
        ak.sum(
            (abs(events.LHEPart.pdgId) >= 11) & (abs(events.LHEPart.pdgId) < 15), axis=1
        )
        == 2
    )
    & (
        ak.sum(
            (abs(events.LHEPart.pdgId) >= 15) & (abs(events.LHEPart.pdgId) < 19), axis=1
        )
        == 0
    ),
)

semilep_lhe = Cut(
    name="semilep_lhe",
    params={},
    function=lambda events, params, **kwargs: (
        ak.sum(
            (abs(events.LHEPart.pdgId) >= 11) & (abs(events.LHEPart.pdgId) < 19), axis=1
        )
        == 2
    )
)

semileptonic_presel= Cut(
    name="semileptonic",
    params={
        "njet": 4,
        "nbjet": 3,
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