from collections.abc import Iterable
import awkward as ak
import numpy as np
import correctionlib
from pocket_coffea.lib.triggers import get_trigger_mask_byprimarydataset
from pocket_coffea.lib.cut_functions import get_JetVetoMap_Mask
from pocket_coffea.lib.cut_definition import Cut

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

def semileptonic(events, params, year, sample, **kwargs):

    has_one_electron = events.nElectronGood == 1
    has_one_muon = events.nMuonGood == 1

    mask = (
        (events.nLeptonGood == 1)
        &
        # Here we properly distinguish between leading muon and leading electron
        (
            (
                has_one_electron
                & (
                    ak.firsts(events.LeptonGood.pt)
                    > params["pt_leading_electron"][year]
                )
            )
            | (
                has_one_muon
                & (ak.firsts(events.LeptonGood.pt) > params["pt_leading_muon"][year])
            )
        )
        & (events.nLeptonVeto == 0)
        & (events.nJetGood >= params["njet"])
        & (events.nBJetGood >= params["nbjet"])
        & (events.PuppiMET.pt > params["met"])
    )

    # Pad None values with False
    return ak.where(ak.is_none(mask), False, mask)

def triggerSF_singlelepton(events, params, year, sample, **kwargs):
    mask = (
        (events.nMuonGood == 1)
        & (events.nElectronGood == 1)
        & (ak.firsts(events.MuonGood.pt) > params["pt_muon"][year])
        & (ak.firsts(events.ElectronGood.pt) > params["pt_electron"][year])
        & (events.nLeptonVeto == 0)
        & (events.nJetGood >= params["njet"])
    )
    return ak.where(ak.is_none(mask), False, mask)
    
def eq_genTtbarId_100(events, params, year, sample, **kwargs):
    """
    This function returns a mask for events where genTtbarId % 100 == params["genTtbarId"]
    or the logic OR of masks in the case in which params["genTtbarId"] is an iterable.
    The dictionary for genTtbarId % 100 is the following
    (taken from https://twiki.cern.ch/twiki/bin/view/CMSPublic/GenHFHadronMatcher, visited on 23.11.2023):
    0  : "tt+LF",
    41 : "tt+c",
    42 : "tt+2c",
    43 : "tt+cc",
    44 : "tt+c2c",
    45 : "tt+2c2c",
    46 : "tt+C",
    51 : "tt+b",
    52 : "tt+2b",
    53 : "tt+bb",
    54 : "tt+b2b",
    55 : "tt+2b2b",
    56 : "tt+B",
    """
    allowed_ids = [0, 41, 42, 43, 44, 45, 46, 51, 52, 53, 54, 55, 56]
    if type(params["genTtbarId"]) == int:
        if params["genTtbarId"] in allowed_ids:
            return events.genTtbarId % 100 == params["genTtbarId"]
        else:
            raise Exception(f"The cut on genTtbarId % 100 must be an integer between 0 and 56.\nPossible choices:{allowed_ids}")
    elif isinstance(params["genTtbarId"], Iterable):
        mask = ak.zeros_like(events.event, dtype=bool)
        for _id in params["genTtbarId"]:
            if _id in allowed_ids:
                mask = mask | (events.genTtbarId % 100 == _id)
            else:
                raise Exception(f"The cut on genTtbarId % 100 must be an integer between 0 and 56.\nPossible choices:{allowed_ids}")
        return mask
    else:
        raise Exception(f'params["genTtbarId"] must be an integer or an iterable of integers between 0 and 56.\nPossible choices:{allowed_ids}')
        

def ttB_masks(events, params, processor_params, year, isMC, **kwargs):
	""" Categorization of ttbar events according to genTtbar ID, see reference here:
	 https://twiki.cern.ch/twiki/bin/view/CMSPublic/GenHFHadronMatcher#Event_categorization_example_1 """ 
	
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

def req_nLep_min(events, params, processor_params, year, isMC, **kwargs):
    leptons = ak.with_name(
        ak.concatenate((events.Muon, events.Electron), axis=1),
        name='PtEtaPhiMCandidate',
    )
    mask = ak.num(leptons.pt)>=params["nLep"]
    return ak.where(ak.is_none(mask), False, mask)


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

	