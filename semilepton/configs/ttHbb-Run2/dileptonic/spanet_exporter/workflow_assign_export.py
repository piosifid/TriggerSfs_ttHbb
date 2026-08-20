import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.deltaR_matching import metric_eta, metric_phi
from pocket_coffea.lib.deltaR_matching import object_matching
from pocket_coffea.lib.jets import met_xy_correction
# from pocket_coffea.lib.parton_provenance import get_partons_provenance_ttHbb_dileptonic, get_partons_provenance_ttbb4F, get_partons_provenance_tt5F
from common_config.common_functions.parton_provenance_functions_DL import get_spanet_idc_DL
from pocket_coffea.lib.objects import get_dilepton

class ttHbb_DL_assign_export(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        # self.isRun3 = True if self.params["run_period"]=='Run3' else False

    def define_common_variables_before_presel(self, variation):
        METcol = "MET"
        ### Apply MET-xy corrections
        met_pt_corr, met_phi_corr = met_xy_correction(self.params, self.events, METcol, self._year, self._era)
        self.events[METcol] = ak.with_field(self.events[METcol], met_pt_corr, "pt_corr")
        self.events[METcol] = ak.with_field(self.events[METcol], met_phi_corr, "phi_corr")

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        self.events["ll"] = get_dilepton(
            self.events.ElectronGood, self.events.MuonGood
        )

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)

        if self._sample.startswith("MC_ttHToBB") or self._sample.startswith("ttHTobb"):
            print(self._sample)
            self.events["SPANetIdc"] = get_spanet_idc_DL(events=self.events, pdgId_of_X=25)
        elif self._sample.startswith("TTbb"):
            print(self._sample)
            self.events["SPANetIdc"] = get_spanet_idc_DL(events=self.events, pdgId_of_X=21)
        else:
            self.events["SPANetIdc"] = ak.zip(
                {
                    "Idx_X_b1": None,
                    "Idx_X_b2": None,
                    "Idx_t_b": None,
                    "Idx_t_lep": None,
                    "Idx_at_b": None,
                    "Idx_at_lep": None
                }
            )
        # print(self.events["JetGood"].keys()bRegCorr)
        btagAlgo = self.params.btagging.working_point[self._year]["btagging_algorithm"]
        for wp, val in self.params.btagging.working_point[self._year]["btagging_WP"].items():
            if wp=="H": wp="T"
            self.events["JetGood"] = ak.with_field(
                self.events["JetGood"],
                ak.values_astype(self.events["JetGood"][btagAlgo] > val, int),
                f"btag_{wp}"
            )

        isElectron = abs(self.events["LeptonGood"].pdgId) == 11
        self.events["LeptonGood"] = ak.with_field(
            self.events["LeptonGood"], isElectron * 1, "isElectron"
        )

        jet_phi = self.events["JetGood"].phi
        self.events["JetGood"] = ak.with_field(self.events["JetGood"], np.sin(jet_phi), "sin_phi")
        self.events["JetGood"] = ak.with_field(self.events["JetGood"], np.cos(jet_phi), "cos_phi")        
        lepton_phi = self.events["LeptonGood"].phi
        self.events["LeptonGood"] = ak.with_field(self.events["LeptonGood"], np.sin(lepton_phi), "sin_phi")
        self.events["LeptonGood"] = ak.with_field(self.events["LeptonGood"], np.cos(lepton_phi), "cos_phi")
        MET_phi_corr = self.events["MET"].phi_corr
        self.events["MET"] = ak.with_field(self.events["MET"], np.sin(MET_phi_corr), "sin_phi_corr")
        self.events["MET"] = ak.with_field(self.events["MET"], np.cos(MET_phi_corr), "cos_phi_corr")
        # PuppiMet_phi = self.events["PuppiMET"].phi
        # self.events["PuppiMET"] = ak.with_field(self.events["PuppiMET"], np.sin(PuppiMet_phi), "sin_phi")
        # self.events["PuppiMET"] = ak.with_field(self.events["PuppiMET"], np.cos(PuppiMet_phi), "cos_phi")
        self.events["Event"] = ak.zip({"HT": ak.sum(self.events["JetGood"].pt, axis = 1)})
        # print(self.events["HT"])
        # self.events["HT"] = ak.with_filed
        ### B-jet energy regression
        regressed_jets = self.events.JetGood
        regressed_pt = regressed_jets.pt * regressed_jets.bRegCorr
        regressed_jets = ak.with_field(
            regressed_jets, regressed_pt, "pt"
        )

        ### For each event, calculate mX if possible
        b1 = ak.unflatten(self.events["SPANetIdc"]["Idx_X_b1"], 1)
        b2 = ak.unflatten(self.events["SPANetIdc"]["Idx_X_b2"], 1)
        xjets = ak.concatenate((b1, b2), axis = 1)
        xjets = xjets[xjets != -1]
        xjets = ak.pad_none(xjets, 2)
        xjetsR = regressed_jets[xjets]
        xjets = self.events.JetGood[xjets]
        mX = (xjets[:, 0] + xjets[:, 1]).mass
        mXR = (xjetsR[:, 0] + xjetsR[:, 1]).mass
        self.events["Event"] = ak.with_field(self.events["Event"], mX, "mXt")
        self.events["Event"] = ak.with_field(self.events["Event"], mXR, "mXtR")


        # print(self._sample)
        deltaR = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"]), axis=2)
        deltaEta = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"], metric=metric_eta), axis=2)
        deltaPhi = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"], metric=metric_phi), axis=2)
        deltaR = deltaR[deltaR > 0.]
        deltaEta = deltaEta[deltaEta > 0.]
        deltaPhi = deltaPhi[deltaPhi > 0.]

        # Get the deltaR with no possibility of repetition of identical b-jet pairs

        # Get all the possible combinations of b-jet pairs
        pairs = ak.argcombinations(self.events["BJetGood"], 2, axis=1)
        b1 = self.events.BJetGood[pairs.slot0]
        b2 = self.events.BJetGood[pairs.slot1]

        # Compute deltaR between the pairs
        deltaR_unique = b1.delta_r(b2)
        idx_pairs_sorted = ak.argsort(deltaR_unique, axis=1)
        pairs_sorted = pairs[idx_pairs_sorted]

        # Compute the minimum deltaR(b, b), deltaEta(b, b), deltaPhi(b, b) and the invariant mass of the closest b-jet pair
        self.events["deltaRbb_min"] = ak.min(deltaR, axis=1)
        self.events["deltaEtabb_min"] = ak.min(deltaEta, axis=1)
        self.events["deltaPhibb_min"] = ak.min(deltaPhi, axis=1)
        self.events["mbb_dRmin"] = (self.events.BJetGood[pairs_sorted.slot0] + self.events.BJetGood[pairs_sorted.slot1]).mass

