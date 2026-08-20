import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.deltaR_matching import metric_eta, metric_phi
from pocket_coffea.lib.deltaR_matching import object_matching
from pocket_coffea.lib.parton_provenance import get_partons_provenance_ttHbb_dileptonic, get_partons_provenance_ttbb4F, get_partons_provenance_tt5F
from parton_provenance_DL_test import get_partons_provenance_ttHbb_dileptonic_v2
from pocket_coffea.lib.objects import get_dilepton

class ttHbb_DL_spanet(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        # self.isRun3 = True if self.params["run_period"]=='Run3' else False

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        self.events["ll"] = get_dilepton(
            self.events.ElectronGood, self.events.MuonGood
        )

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)

        if self._sample == "TTH_Hto2B":
            isOutgoing = self.events.LHEPart.status == 1
            isParton = (abs(self.events.LHEPart.pdgId) < 6) | (
                    self.events.LHEPart.pdgId == 21
            )
            quarks = self.events.LHEPart[isOutgoing & isParton]
            higgs = self.events.GenPart[
                (self.events.GenPart.pdgId == 25)
                & (self.events.GenPart.hasFlags(['fromHardProcess']))
                ]
            higgs = higgs[ak.num(higgs.childrenIdxG, axis = 2) == 2]
            higgs_partons = ak.flatten(higgs.children, axis = 2)
            ### Naming the quark array in this particular way will make more functions accessible
            ### (Similar as to vector.register_awkward() and "Momentum4D")

            ### IMPORTANT: FOR MY VERSION OF get_partons_provenance_ttHbb_dileptonic_v2
            ### higgs_partons HAS TO BE CONCATENATED BEFORE quarks!!!
            quarks = ak.with_name(
                ak.concatenate((higgs_partons, quarks), axis = 1),
                name = 'PtEtaPhiMCandidate',
            )
            ### Obtain parton provenance and match partons to RECO-level jets
            prov = get_partons_provenance_ttHbb_dileptonic_v2(quarks.pdgId, ak.ArrayBuilder()).snapshot()
            # std_prov = ak.Array([1, 1, -1, 2, 3])
            # prov2 = ak.broadcast_arrays(std_prov, quarks.pdgId)[0]
            # print(prov)
            # print(prov2)
            sm4 = ak.where(ak.num(quarks.pdgId, axis=1)<5)
            # print(ak.to_list(ak.num(quarks.pdgId, axis=1)))
            # print(ak.to_list(ak.num(prov, axis=1)))
            # print(quarks.pdgId[sm4])
            # print(prov[sm4])

            quarks = ak.with_field(quarks, prov, "provenance")
            q_matched, j_matched, dR = object_matching(
                quarks, self.events.JetGood, dr_min = .4
            )
            self.events["Quark"] = quarks
            self.events["QuarkMatched"] = q_matched
            self.events["JetGoodMatched"] = j_matched
            ### Create SPANet mask based on provenance
            indices = ak.local_index(q_matched)
            ### Not matched --> provenance = -1
            prov = ak.fill_none(q_matched.provenance, -1)
            ### Higgs
            H = indices[prov == 1]
            H = ak.fill_none(ak.pad_none(H, 2), -1)
            idx_H_b1 = H[:, 0]
            idx_H_b2 = H[:, 1]

            tB = indices[ak.fill_none(q_matched.provenance, -1) == 2]
            tB = ak.fill_none(ak.pad_none(tB, 1), -1)
            idx_t_b = tB[:, 0]
            ### Leptonic top
            atB = indices[ak.fill_none(q_matched.provenance, -1) == 3]
            atB = ak.fill_none(ak.pad_none(atB, 1), -1)
            idx_at_b = atB[:, 0]

            # print(ak.num(self.events["LeptonGood"].pdgId, axis=1))
            # print(ak.num(self.events["JetGood"], axis=1))
            # print(ak.num(self.events["JetGoodMatched"], axis=1))
            # print(idx_H_b1)
            # print(idx_H_b2)
            # print(idx_t_b)
            # print(idx_at_b)
            lepIdx = ak.local_index(self.events["LeptonGood"].charge)            
            tLep = lepIdx[ak.fill_none(self.events["LeptonGood"].charge, -1) == 1]
            idx_t_lep = ak.fill_none(ak.pad_none(tLep, 1), -1)[:, 0]


            self.events["SPANetIdc"] = ak.zip(
                {
                    "Idx_X_b1": idx_H_b1,
                    "Idx_X_b2": idx_H_b2,
                    "Idx_t_b": idx_t_b,
                    "Idx_t_lep": idx_t_lep,
                    "Idx_at_b": idx_at_b,
                    "Idx_at_lep": 1-idx_t_lep
                }
            )            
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
        PuppiMet_phi = self.events["PuppiMET"].phi
        self.events["PuppiMET"] = ak.with_field(self.events["PuppiMET"], np.sin(PuppiMet_phi), "sin_phi")
        self.events["PuppiMET"] = ak.with_field(self.events["PuppiMET"], np.cos(PuppiMet_phi), "cos_phi")
        self.events["Event"] = ak.zip({"HT": ak.sum(self.events["JetGood"].pt, axis = 1)})
        # print(self.events["HT"])
        # self.events["HT"] = ak.with_filed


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

