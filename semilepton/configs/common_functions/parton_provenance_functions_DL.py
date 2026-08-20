import awkward as ak
import numpy as np
from pocket_coffea.lib.deltaR_matching import object_matching

def get_spanet_idc_DL(events, pdgId_of_X):
    gen_quarks = events.GenPart[(
        events.GenPart.hasFlags(['isFirstCopy']) 
        & events.GenPart.hasFlags(['fromHardProcess']) 
        & (abs(events.GenPart.pdgId) == 5)
        & (~ak.is_none(events.GenPart.parent.pdgId, axis=1))
    )]
    gen_quarks = gen_quarks[((abs(gen_quarks.parent.pdgId)==6) | (gen_quarks.parent.pdgId==pdgId_of_X))]
    quarks = ak.with_name(
        gen_quarks, 
        name='PtEtaPhiMCandidate'
    )
    print(gen_quarks.parent.pdgId)
    quarks = ak.with_field(quarks, gen_quarks.parent.pdgId, "parentId")

    # Match quarks to reco/gen jets
    q_matched, j_matched, dR = object_matching(
        quarks, events.JetGood, dr_min = .4
    )

    # Not matched --> provenance = -1
    prov = ak.fill_none(q_matched.parentId, -1)

    # Save index of jets matched to bquarks from X (H/gluon)
    indices = ak.local_index(q_matched.pt)
    X = indices[prov == pdgId_of_X]
    X = ak.fill_none(ak.pad_none(X, 2), -1)
    idx_X_b1 = X[:, 0]
    idx_X_b2 = X[:, 1]

    # Same for t and at
    tB = indices[prov == 6]
    tB = ak.fill_none(ak.pad_none(tB, 1), -1)
    idx_t_b = tB[:, 0]
    atB = indices[prov == -6]
    atB = ak.fill_none(ak.pad_none(atB, 1), -1)
    idx_at_b = atB[:, 0]
    
    # Infer lepton provenance from charge
    lepIdx = ak.local_index(events["LeptonGood"].charge)            
    tLep = lepIdx[ak.fill_none(events["LeptonGood"].charge, -1) == 1]
    idx_t_lep = ak.fill_none(ak.pad_none(tLep, 1), -1)[:, 0]


    spanet_idcs = ak.zip(
        {
            "Idx_X_b1": idx_X_b1,
            "Idx_X_b2": idx_X_b2,
            "Idx_t_b": idx_t_b,
            "Idx_t_lep": idx_t_lep,
            "Idx_at_b": idx_at_b,
            "Idx_at_lep": 1-idx_t_lep
        }
    )
    return spanet_idcs



def get_spanet_idc_DL_from_pattern(events, provenance_pattern, pdgId_of_X):
    gen_quarks = events.GenPart[(
        events.GenPart.hasFlags(['isFirstCopy']) 
        & events.GenPart.hasFlags(['fromHardProcess']) 
        & (abs(events.GenPart.pdgId) == 5)
        & (~ak.is_none(events.GenPart.parent.pdgId, axis=1))
    )]
    gen_quarks = gen_quarks[((abs(gen_quarks.parent.pdgId)==6) | (gen_quarks.parent.pdgId==pdgId_of_X))]
    quarks = ak.with_name(
        gen_quarks, 
        name='PtEtaPhiMCandidate'
    )
    print(gen_quarks.parent.pdgId)
    # Check if the correct numbebr of quarks were selected
    if not ak.all(ak.num(quarks)==4):
        print(gen_quarks.parent.pdgId[ak.num(quarks)!=4])
        # print(ak.is_none(gen_quarks.parent.pdgId, axis=1)[ak.num(quarks)!=4])
        raise Exception("Problem with Assignment: Number of gen b != 4")

    # Check if ordering is consistent and corresponds to [g, g, t, at]
    q_prov_pdgId = ak.to_regular(gen_quarks.parent.pdgId)
    provenance_pattern = np.array(provenance_pattern, dtype=int)
    ordering_conditions_failed = [
        any(np.argwhere(q_prov_pdgId==6)[:, 1] != np.argwhere(provenance_pattern==2)[0,0]),
        any(np.argwhere(q_prov_pdgId==-6)[:, 1] != np.argwhere(provenance_pattern==3)[0,0]),
        any(np.argwhere(q_prov_pdgId==pdgId_of_X)[:, 1][::2] != np.argwhere(provenance_pattern==1)[0,0]),
        any(np.argwhere(q_prov_pdgId==pdgId_of_X)[:, 1][1::2] != np.argwhere(provenance_pattern==1)[1,0])
    ]
    if any(ordering_conditions_failed):
        raise Exception("Problem with Ordering of genquarks")

    # Save provenance for quarks corresponding to this ordering
    prov = np.repeat(provenance_pattern[None,:], len(quarks), axis=0)
    quarks = ak.with_field(quarks, prov, "provenance")

    # Match quarks to reco/gen jets
    q_matched, j_matched, dR = object_matching(
        quarks, events.JetGood, dr_min = .4
    )

    # Not matched --> provenance = -1
    prov = ak.fill_none(q_matched.provenance, -1)

    # Save index of jets matched to bquarks from X (H/gluon)
    indices = ak.local_index(q_matched.pt)
    X = indices[prov == 1]
    X = ak.fill_none(ak.pad_none(X, 2), -1)
    idx_X_b1 = X[:, 0]
    idx_X_b2 = X[:, 1]

    # Same for t and at
    tB = indices[ak.fill_none(q_matched.provenance, -1) == 2]
    tB = ak.fill_none(ak.pad_none(tB, 1), -1)
    idx_t_b = tB[:, 0]
    atB = indices[ak.fill_none(q_matched.provenance, -1) == 3]
    atB = ak.fill_none(ak.pad_none(atB, 1), -1)
    idx_at_b = atB[:, 0]
    
    # Infer lepton provenance from charge
    lepIdx = ak.local_index(events["LeptonGood"].charge)            
    tLep = lepIdx[ak.fill_none(events["LeptonGood"].charge, -1) == 1]
    idx_t_lep = ak.fill_none(ak.pad_none(tLep, 1), -1)[:, 0]


    spanet_idcs = ak.zip(
        {
            "Idx_X_b1": idx_X_b1,
            "Idx_X_b2": idx_X_b2,
            "Idx_t_b": idx_t_b,
            "Idx_t_lep": idx_t_lep,
            "Idx_at_b": idx_at_b,
            "Idx_at_lep": 1-idx_t_lep
        }
    )
    return spanet_idcs