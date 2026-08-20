import numpy as np

def electron_veto_selection(events, lepton_flavour, params):

    leptons = events[lepton_flavour]
    cuts = params.object_preselection[lepton_flavour]
    # Requirements on pT and eta
    passes_eta = abs(leptons.eta) < cuts["eta"]
    passes_pt = leptons.pt > cuts["pt"]

    if lepton_flavour == "Electron":
        # Requirements on SuperCluster eta, isolation and id
        etaSC = abs(leptons.deltaEtaSC + leptons.eta)
        passes_SC = np.invert((etaSC >= 1.4442) & (etaSC <= 1.5660))
        passes_iso = True
        if "iso" in cuts.keys():
            passes_iso = leptons.pfRelIso03_all < cuts["iso"]
        # Use cutBased ID to select electrons passing the veto WP
        # veto:1; loose:2; medium:3; tight:4; mvaFall17V2Iso_WP80:5; mvaFall17V2Iso_WP90:6
        passes_id = leptons["cutBased"] >= cuts["veto_wp"]

        good_leptons = passes_eta & passes_pt & passes_SC & passes_iso & passes_id

    else:
        raise ValueError(f"""Lepton flavour {lepton_flavour} not supported for selection.
        To veto muons, please use the default lepton_selection function requiring the looseId.""")
    return leptons[good_leptons]