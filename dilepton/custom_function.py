from collections.abc import Iterable
import awkward as ak
import numpy as np
import correctionlib
from pocket_coffea.lib.triggers import get_trigger_mask_byprimarydataset
from pocket_coffea.lib.cut_functions import get_JetVetoMap_Mask
from pocket_coffea.lib.cut_definition import Cut
import math

import copy
import importlib
import gzip
import cloudpickle
from coffea.jetmet_tools import  CorrectedMETFactory
from pocket_coffea.lib.deltaR_matching import get_matching_pairs_indices, object_matching
from scipy.optimize import fsolve
import matplotlib.pyplot as plt
from parton import mkPDF
from numba import njit, float64


def electron_is_leak(e):
    # C++ condition:
    # (eta + deltaEtaSC) > 1.5660 AND seediEtaOriX < 45 AND seediPhiOriY > 72
    sc_eta = e.eta + e.deltaEtaSC
    return (sc_eta > 1.5660) & (e.seediEtaOriX < 45) & (e.seediPhiOriY > 72)

def has_leak_in_selected_electrons(events):
    """
    Returns a per-event boolean: True if any electron used in the dilepton pair is in the leak region.
    If LeptonGood doesn't carry electron indices, falls back to 'any event electron is leak'.
    """
    # Case 1: We can dereference which leptons are electrons
    if hasattr(events.LeptonGood, "electronIdx"):
        # pick the electron indices for the two leptons, but only where the lepton is actually an electron
        eidx_in_pair = ak.mask(events.LeptonGood.electronIdx, abs(events.LeptonGood.pdgId) == 11)
        # gather the actual ElectronGood objects that correspond to those indices
        e_in_pair = events.ElectronGood[eidx_in_pair]
        # event has a leak if ANY of those selected electrons is in the leak region
        return ak.fill_none(ak.any(electron_is_leak(e_in_pair), axis=1), False)
    # Case 2: No mapping available → conservative fallback
    return ak.fill_none(ak.any(electron_is_leak(events.ElectronGood), axis=1), False)

def has_leak_in_selected_electrons(events):
    if hasattr(events.LeptonGood, "electronIdx"):
        eidx = ak.mask(events.LeptonGood.electronIdx, abs(events.LeptonGood.pdgId) == 11)
        e_in_pair = ak.drop_none(events.ElectronGood[eidx], axis=1)
        return ak.fill_none(ak.any(electron_is_leak(e_in_pair), axis=1), False)
    return ak.fill_none(ak.any(electron_is_leak(events.ElectronGood), axis=1), False)


def dileptonic(events, params, year, processor_params, sample, isMC, **kwargs):
    # testing(processor_params, events, year)
    lepIds = abs(ak.mask(events.LeptonGood.pdgId, events.nLeptonGood == 2))

    is_em = ak.where(lepIds[:,0] + lepIds[:,1] == 24, True, False) #11 + 13 = 24
    is_em = is_em# & get_trigger_mask_byprimarydataset(events, processor_params.HLT_triggers, year, isMC, primaryDatasets=["MuonEG", "SingleMuon", "SingleEle"])
    
    is_mm = ak.where(lepIds[:,0] + lepIds[:,1] == 26, True, False) #13 + 13 = 26
    is_mm = is_mm# & get_trigger_mask_byprimarydataset(events, processor_params.HLT_triggers, year, isMC, primaryDatasets=["DoubleMuon", "SingleMuon"])
    
    is_ee = ak.where(lepIds[:,0] + lepIds[:,1] == 22, True, False) #11 + 11 = 22
    is_ee = is_ee# & get_trigger_mask_byprimarydataset(events, processor_params.HLT_triggers, year, isMC, primaryDatasets=["DoubleEle", "SingleEle"])
    
    if year in ["2022_preEE", "2022_postEE", "2023_preBPIX", "2023_postBPIX", "2023_preBPix", "2023_postBPix", ]:
        correct_year_mapping = {
        "2023_postBPix": "2023_postBPix",
        "2023_preBPix": "2023_preBPix" # Fix incorrect case
        }
        # Apply correction if necessary
        year_corrected = correct_year_mapping.get(year, year)
        mask_jetVetoMap = get_JetVetoMap_Mask(events, params, year_corrected, processor_params, sample, isMC, **kwargs)
    else:
        mask_jetVetoMap = True
        
    # --- Option B: veto only ee/em if their selected electrons hit the leak region ---
    #has_leak = has_leak_in_selected_electrons(events)
    # pass the leak gate if: it's μμ  OR  there is NO leak among the selected electrons
    #mask_leak = (~(is_ee | is_em)) | (~has_leak)

    
    mask = (
        (events.nLeptonGood == 2)
        & (ak.firsts(events.LeptonGood.pt) >= params["pt_leading_lepton"])
        & (ak.mask(events.LeptonGood.pt>=params["pt_subleading_lepton"], ak.num(events.LeptonGood.pt)>=2)[:,1])
        & (ak.sum(events.LeptonGood.charge, axis=1) == 0)
        & (events.nJetGood >= params["njet"])
        & (events.nBJetGood >= params["nbjet"])
        #& (events.PuppiMET.pt > params["met"])
        & mask_jetVetoMap
        #& mask_leak
         & (is_em
           | (is_mm & (
                (events.ll.mass > params["dy_window"]["stop"])
                | ((events.ll.mass > params["m_ee_mumu_min"])
                   & (events.ll.mass < params["dy_window"]["start"]))
             ) & (events.PuppiMET.pt > params["met"])
           )
           | (is_ee & (
                (events.ll.mass > params["dy_window"]["stop"])
                | ((events.ll.mass > params["m_ee_mumu_min"])
                   & (events.ll.mass < params["dy_window"]["start"]))
             ) & (events.PuppiMET.pt > params["met"])
           )
        )
    )
    return ak.where(ak.is_none(mask), False, mask)
    
def custom_dilepton(events, params, year, processor_params, **kwargs):
	if params["selec"] == "ee":
		SF = ((events.nMuonGood == 0) & (events.nElectronGood == 2))
		OS = events.ll.charge == 0

		mask = (
			(events.nLeptonGood == 2)
			& OS & SF
		)
		return ak.where(ak.is_none(mask), False, mask)
	elif params["selec"] == "em":
		SF = ((events.nMuonGood == 1) & (events.nElectronGood == 1))
		OS = events.ll.charge == 0

		mask = (
			(events.nLeptonGood == 2)
			& OS & SF
		)
		return ak.where(ak.is_none(mask), False, mask)
	elif params["selec"] == "mm":
		SF = ((events.nMuonGood == 2) & (events.nElectronGood == 0))
		OS = events.ll.charge == 0

		mask = (
			(events.nLeptonGood == 2)
			& OS & SF
		)
		return ak.where(ak.is_none(mask), False, mask)
	else:
		raise Exception("selection name not valid") 

def get_ttB_id(ttBid):
    return Cut(
        name="ttB_cut",
        params={"ttBId": ttBid},
        function= ttB_masks,
    )

def ttB_masks(events, params, processor_params, year, isMC, **kwargs):
	genTtbarId = events["genTtbarId"]
	if params["ttBId"] == "ttB":
		return (((abs(genTtbarId) % 100) == 51)
			| ((abs(genTtbarId) % 100) == 52)
			| ((abs(genTtbarId) % 100) == 53)
			| ((abs(genTtbarId) % 100) == 54)
			| ((abs(genTtbarId) % 100) == 55))
	elif params["ttBId"] == "ttC":
		return (((abs(genTtbarId) % 100) == 41)
		    | ((abs(genTtbarId) % 100) == 42)
			| ((abs(genTtbarId) % 100) == 43)
			| ((abs(genTtbarId) % 100) == 44)
			| ((abs(genTtbarId) % 100) == 45))
	elif params["ttBId"] == "ttLF":
		return ~(((abs(genTtbarId) % 100) == 41)
			| ((abs(genTtbarId) % 100) == 42)
			| ((abs(genTtbarId) % 100) == 43)
			| ((abs(genTtbarId) % 100) == 44)
			| ((abs(genTtbarId) % 100) == 45)
			| ((abs(genTtbarId) % 100) == 51)
			| ((abs(genTtbarId) % 100) == 52)
			| ((abs(genTtbarId) % 100) == 53)
			| ((abs(genTtbarId) % 100) == 54)
			| ((abs(genTtbarId) % 100) == 55))
    
def get_MET_min(thresh):
    return Cut(
        name=f"met_ge_{thresh}",
        params={"th": thresh},
        function=lambda events, params, **k: events.PuppiMET.pt >= params["th"],
    )

def get_MET_less(thresh):
    return Cut(
        name=f"met_lt_{thresh}",
        params={"th": thresh},
        function=lambda events, params, **k: events.PuppiMET.pt < params["th"],
    )

def get_nPVless(n):
    return Cut(
        name=f"npv_lt_{n}",
        params={"n": n},
        function=lambda events, params, **k: ak.values_astype(
            ak.fill_none(events.PV.npvsGood < params["n"], False), bool
        ),
    )

def get_nJets_min(n):
    return Cut(
        name=f"njets_ge_{n}",
        params={"n": n},
        function=lambda events, params, **k: ak.num(events.JetGood, axis=1) >= params["n"],
    )
def get_nJets_less(n):
    return Cut(
        name=f"njets_lt_{n}",
        params={"n": n},
        function=lambda events, params, **k: ak.num(events.JetGood, axis=1) < params["n"],
    )
def get_Electron_min(n):
    return Cut(
        name=f"njets_ge_{n}",
        params={"n": n},
        function=lambda events, params, **k: ak.num(events.JetGood, axis=1) >= params["n"],
    )
def get_nJets_less(n):
    return Cut(
        name=f"njets_lt_{n}",
        params={"n": n},
        function=lambda events, params, **k: ak.num(events.JetGood, axis=1) < params["n"],
    )
