import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.deltaR_matching import metric_eta, metric_phi
from pocket_coffea.lib.deltaR_matching import object_matching
from pocket_coffea.lib.parton_provenance import get_partons_provenance_ttHbb, get_partons_provenance_ttbb4F, get_partons_provenance_tt5F
from pocket_coffea.lib.objects import get_dilepton
from spanet_model_onnx import spanet_model


class ttHbb_Run3_spanetEval(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        if not "onnx_file" in self.workflow_options:
            raise ValueError("Key `onnx_file` not found in workflow options. Please specify the path to the ONNX model.")
        elif not self.workflow_options["onnx_file"].endswith(".onnx"):
            raise ValueError("Key `onnx_file` should be the path of an ONNX model.")
        elif not "event_file" in self.workflow_options:
            raise ValueError("Key `event_file` not found in workflow options. Please specify the path to the event file.")
        self.onnx_file = self.workflow_options["onnx_file"]
        self.event_file = self.workflow_options["event_file"]


    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        self.events["ll"] = get_dilepton(
            self.events.ElectronGood, self.events.MuonGood
        )

    def process_extra_after_presel(self, variation) -> ak.Array:
        super().process_extra_after_presel(variation)

        ### Create columns for spanet inputs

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

        ### Load spanet model
        MyModel = spanet_model(self.onnx_file, self.event_file, self.events, padding={
            "JetGood": 20,
            "LeptonGood": 3
        })
        spanet_output = MyModel.session_output
        # print(spanet_output.keys())
        # print(spanet_output["EVENT/TTH_Hto2B"])
        proc_scores = {}
        for key in spanet_output.keys():
            if key.startswith("EVENT"):

                # print(key[6:])
                # self.events["spascore_"+key[6:]] = spanet_output[key][:,1]
                proc_scores[key[6:]] = spanet_output[key][:,1]
        self.events["spanet_classifier_scores"] = ak.zip(proc_scores)
        llr_sig_vs_ttbb = proc_scores["TTH"]/(proc_scores["TTH"]+proc_scores["ttbb"])
        llr_sig_vs_ttbb_ttb = proc_scores["TTH"]/(proc_scores["TTH"]+proc_scores["ttbb"]+proc_scores["ttb"])
        llr_sig_vs_ttB = proc_scores["TTH"]/(proc_scores["TTH"]+proc_scores["ttbb"]+proc_scores["ttb"]+proc_scores["tt2b"])

        signal_llrs = {
            "llr_sig_vs_ttbb": llr_sig_vs_ttbb,
            "llr_sig_vs_ttbb_scaled": 2*(llr_sig_vs_ttbb-0.5),
            "llr_sig_vs_ttbb_ttb": llr_sig_vs_ttbb_ttb,
            "llr_sig_vs_ttbb_ttb_scaled": 2*(llr_sig_vs_ttbb_ttb-0.5),
            "llr_sig_vs_ttB": llr_sig_vs_ttB,
            "llr_sig_vs_ttB_scaled": 2*(llr_sig_vs_ttB-0.5)
        }
        # print(signal_llrs)
        self.events["spanet_classifier_signal_llrs"] = ak.zip(signal_llrs)
        max_bkg_score = np.max(np.array([proc_scores[bkg] for bkg in ["ttb", "ttbb", "tt2b", "ttLF", "ttC"]]), axis=0)
        sig_score_diff = proc_scores["TTH"] - max_bkg_score
        self.events["spanet_class_signal_score_diff"] = sig_score_diff
                # self.events["spanet_classifier_scores"] = ak.zip(
                    # {key[6:]: spanet_output[key][:,1]}
                # )
        # print(self.events["spanet_classifier_scores"]["ttC"])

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

