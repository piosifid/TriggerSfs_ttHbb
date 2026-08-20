import awkward as ak
import numpy as np
import custom_function
import Base_processor
from Base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.deltaR_matching import metric_eta, metric_phi
from pocket_coffea.lib.deltaR_matching import object_matching
from pocket_coffea.lib.parton_provenance import get_partons_provenance_ttHbb, get_partons_provenance_ttbb4F, get_partons_provenance_tt5F
from pocket_coffea.lib.objects import (
    getGenLeptons,
    getGenJets,
    get_dilepton,
    get_dijet
)
from pocket_coffea.lib.objects import (
    btagging,
)
import custom_histograms
from custom_histograms import *
import vector
import vector
vector.register_awkward()

class ttHbb_Run2(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        self.isRun2 = True if self.params["run_period"]=='Run2' else False
    def define_custom_axes_extra(self):
        # Add 'era' axis for data samples
        if not self._isMC:
            self.custom_axes += [
                Axis(
                    coll="metadata",
                    field="era",
                    name="era",
                    bins=sorted(set(self.cfg.workflow_options["eras"])),
                    type="strcat",
                    growth=False,
                    label="Era",
                )
            ]
    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        import awkward as ak, numpy as np, sys

        
        # 🔑 Re-sort electrons and muons by descending pT
        self.events["ElectronGood"] = self.events.ElectronGood[
            ak.argsort(self.events.ElectronGood.pt, ascending=False)
        ]
        self.events["MuonGood"] = self.events.MuonGood[
            ak.argsort(self.events.MuonGood.pt, ascending=False)
        ]

        # Rebuild LeptonGood from sorted sub-collections
        leptons = ak.with_name(
            ak.concatenate((self.events.MuonGood, self.events.ElectronGood), axis=1),
            name="PtEtaPhiMCandidate",
        )
        self.events["LeptonGood"] = leptons[ak.argsort(leptons.pt, ascending=False)]

        self.events["ll"] = get_dilepton(
            self.events.ElectronGood, self.events.MuonGood
        )
        
        ##self.events["MyGenLeptons"] = getGenLeptons(
          #  self.events, "Both", self.params
        #)
        #self.events["MyGenLeptons","charge"] = np.sign(self.events["MyGenLeptons"]["pdgId"])

        #self.events["ll"] = get_dilepton(self.events.MyGenLeptons, None)

        #self.events["MyGenJets"] =  getGenJets(self.events, "MyGenLeptons", self.params)
        #self.events["MyGenJets", "pdgId"] = self.events.MyGenJets.partonFlavour
        
        #self.events["dijet"] = get_dijet(self.events.MyGenJets, tagger=None)
    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)
        # ~ print(self.events["BJetGood_L"]["btagDeepFlavB"][1][0:50])
        # ~ print(ak.to_list(self.events["BJetGood_M"]["btagDeepFlavB"][:50]))
        # ~ print(ak.to_list(self.events["BJetGood_L"]["btagDeepFlavB"][:50]))
        # ~ print(self.events["BJetGood_L"])
        # List all keys in the self.events array
        #available_keys = ak.fields(self.events["event"])
        
        #genpart_fields = ak.fields(self.events["GenPart"])
        #print("Available fields in GenPart:", genpart_fields)
        # Compute deltaR(b, b) of all possible b-jet pairs.
        # We require deltaR > 0 to exclude the deltaR between the jets with themselves
        # print(ak.fields(self.events))
        # print(ak.to_list(self.events["event"]))
        deltaR = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"]), axis=2)
        deltaEta = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"], metric=metric_eta), axis=2)
        deltaPhi = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"], metric=metric_phi), axis=2)
        deltaR = deltaR[deltaR > 0.]
        deltaEta = deltaEta[deltaEta > 0.]
        deltaPhi = deltaPhi[deltaPhi > 0.]
        
        # Get the deltaR with no possibility of repetition of identical b-jet pairs

        # Get all the possible combinations of b-jet pairs
        pairs = ak.argcombinations(self.events["BJetGood"], 2, axis=1)
        b1 = self.events["BJetGood"][pairs.slot0]
        b2 = self.events["BJetGood"][pairs.slot1]

        # Compute deltaR between the pairs
        deltaR_unique = b1.delta_r(b2)
        idx_pairs_sorted = ak.argsort(deltaR_unique, axis=1)
        pairs_sorted = pairs[idx_pairs_sorted]

        # Compute the minimum deltaR(b, b), deltaEta(b, b), deltaPhi(b, b) and the invariant mass of the closest b-jet pair
        self.events["deltaRbb_min"] = ak.min(deltaR, axis=1)
        self.events["deltaEtabb_min"] = ak.min(deltaEta, axis=1)
        self.events["deltaPhibb_min"] = ak.min(deltaPhi, axis=1)
        self.events["mbb"] = (self.events["BJetGood"][pairs_sorted.slot0] + self.events["BJetGood"][pairs_sorted.slot1]).mass


class ttHbb_Run3(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        self.isRun3 = True if self.params["run_period"]=='Run3' else False
    def define_custom_axes_extra(self):
        # Add 'era' axis for data samples
        if not self._isMC:
            self.custom_axes += [
                Axis(
                    coll="metadata",
                    field="era",
                    name="era",
                    bins=sorted(set(self.cfg.workflow_options["eras"])),
                    type="strcat",
                    growth=False,
                    label="Era",
                )
            ]

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        import awkward as ak, numpy as np, sys

        
        # 🔑 Re-sort electrons and muons by descending pT
        self.events["ElectronGood"] = self.events.ElectronGood[
            ak.argsort(self.events.ElectronGood.pt, ascending=False)
        ]
        self.events["MuonGood"] = self.events.MuonGood[
            ak.argsort(self.events.MuonGood.pt, ascending=False)
        ]

        # Rebuild LeptonGood from sorted sub-collections
        leptons = ak.with_name(
            ak.concatenate((self.events.MuonGood, self.events.ElectronGood), axis=1),
            name="PtEtaPhiMCandidate",
        )
        self.events["LeptonGood"] = leptons[ak.argsort(leptons.pt, ascending=False)]

        self.events["ll"] = get_dilepton(
            self.events.ElectronGood, self.events.MuonGood
        )
        
        ##self.events["MyGenLeptons"] = getGenLeptons(
          #  self.events, "Both", self.params
        #)
        #self.events["MyGenLeptons","charge"] = np.sign(self.events["MyGenLeptons"]["pdgId"])

        #self.events["ll"] = get_dilepton(self.events.MyGenLeptons, None)

        #self.events["MyGenJets"] =  getGenJets(self.events, "MyGenLeptons", self.params)
        #self.events["MyGenJets", "pdgId"] = self.events.MyGenJets.partonFlavour
        
        #self.events["dijet"] = get_dijet(self.events.MyGenJets, tagger=None)
    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)
        # ~ print(self.events["BJetGood_L"]["btagDeepFlavB"][1][0:50])
        # ~ print(ak.to_list(self.events["BJetGood_M"]["btagDeepFlavB"][:50]))
        # ~ print(ak.to_list(self.events["BJetGood_L"]["btagDeepFlavB"][:50]))
        # ~ print(self.events["BJetGood_L"])
        # List all keys in the self.events array
        #available_keys = ak.fields(self.events["event"])
        
        #genpart_fields = ak.fields(self.events["GenPart"])
        #print("Available fields in GenPart:", genpart_fields)
        # Compute deltaR(b, b) of all possible b-jet pairs.
        # We require deltaR > 0 to exclude the deltaR between the jets with themselves
        # print(ak.fields(self.events))
        # print(ak.to_list(self.events["event"]))
        deltaR = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"]), axis=2)
        deltaEta = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"], metric=metric_eta), axis=2)
        deltaPhi = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"], metric=metric_phi), axis=2)
        deltaR = deltaR[deltaR > 0.]
        deltaEta = deltaEta[deltaEta > 0.]
        deltaPhi = deltaPhi[deltaPhi > 0.]
        
        # Get the deltaR with no possibility of repetition of identical b-jet pairs

        # Get all the possible combinations of b-jet pairs
        pairs = ak.argcombinations(self.events["BJetGood"], 2, axis=1)
        b1 = self.events["BJetGood"][pairs.slot0]
        b2 = self.events["BJetGood"][pairs.slot1]

        # Compute deltaR between the pairs
        deltaR_unique = b1.delta_r(b2)
        idx_pairs_sorted = ak.argsort(deltaR_unique, axis=1)
        pairs_sorted = pairs[idx_pairs_sorted]

        # Compute the minimum deltaR(b, b), deltaEta(b, b), deltaPhi(b, b) and the invariant mass of the closest b-jet pair
        self.events["deltaRbb_min"] = ak.min(deltaR, axis=1)
        self.events["deltaEtabb_min"] = ak.min(deltaEta, axis=1)
        self.events["deltaPhibb_min"] = ak.min(deltaPhi, axis=1)
        self.events["mbb"] = (self.events["BJetGood"][pairs_sorted.slot0] + self.events["BJetGood"][pairs_sorted.slot1]).mass



class semileptonicTriggerProcessor(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)

        #self.output_format["trigger_efficiency"] = {cat: {} for cat in self._categories}

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)
        self.events["ll"] = get_dilepton(
            self.events.ElectronGood, self.events.MuonGood
        )
        ##self.events["MyGenLeptons"] = getGenLeptons(
          #  self.events, "Both", self.params
        #)
        #self.events["MyGenLeptons","charge"] = np.sign(self.events["MyGenLeptons"]["pdgId"])

        #self.events["ll"] = get_dilepton(self.events.MyGenLeptons, None)

        #self.events["MyGenJets"] =  getGenJets(self.events, "MyGenLeptons", self.params)
        #self.events["MyGenJets", "pdgId"] = self.events.MyGenJets.partonFlavour
        
        #self.events["dijet"] = get_dijet(self.events.MyGenJets, tagger=None)
    def get_partons_provenance_ttHbb_dileptonic(self, pdgIds, array_builder):
      """
      This function assigns particle provenance (origin) for b-quarks in a dileptonic ttH -> bb process,
      where the Higgs decays into two b-quarks, and both the top and anti-top quarks decay, producing
      additional b-quarks.

      1 = higgs bquarks,
      2 = top bquark,
      3 = antitop bquark,
      4 = additional radiation (if present)
      """

      for ids in pdgIds:
        from_part = [-1] * max(4, len(ids))
        if len(ids) == 5:
            offset = 1
            from_part[0] = 4
        else:
            offset = 0

        if len(ids) == 4 or len(ids) == 5:
            if ids[0 + offset] == 5:
                from_part[0 + offset] = 2
            if ids[1 + offset] == -5:
                from_part[1 + offset] = 3

            from_part[2 + offset] = 1
            from_part[3 + offset] = 1
        else:

            from_part[0 + offset] = 2
            from_part[1 + offset] = 3
            from_part[2 + offset] = 1
            from_part[3 + offset] = 1

        array_builder.begin_list()
        for i in from_part:
            array_builder.append(i)
        array_builder.end_list()
      return array_builder

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)
        # ~ print(self.events["BJetGood_L"]["btagDeepFlavB"][1][0:50])
        # ~ print(ak.to_list(self.events["BJetGood_M"]["btagDeepFlavB"][:50]))
        # ~ print(ak.to_list(self.events["BJetGood_L"]["btagDeepFlavB"][:50]))
        # ~ print(self.events["BJetGood_L"])
        # List all keys in the self.events array
        #available_keys = ak.fields(self.events["event"])
        
        #genpart_fields = ak.fields(self.events["GenPart"])
        #print("Available fields in GenPart:", genpart_fields)
        # Compute deltaR(b, b) of all possible b-jet pairs.
        # We require deltaR > 0 to exclude the deltaR between the jets with themselves
        # print(ak.fields(self.events))
        # print(ak.to_list(self.events["event"]))
        deltaR = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"]), axis=2)
        deltaEta = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"], metric=metric_eta), axis=2)
        deltaPhi = ak.flatten(self.events["BJetGood"].metric_table(self.events["BJetGood"], metric=metric_phi), axis=2)
        deltaR = deltaR[deltaR > 0.]
        deltaEta = deltaEta[deltaEta > 0.]
        deltaPhi = deltaPhi[deltaPhi > 0.]
        
        # Get the deltaR with no possibility of repetition of identical b-jet pairs

        # Get all the possible combinations of b-jet pairs
        pairs = ak.argcombinations(self.events["BJetGood"], 2, axis=1)
        b1 = self.events["BJetGood"][pairs.slot0]
        b2 = self.events["BJetGood"][pairs.slot1]

        # Compute deltaR between the pairs
        deltaR_unique = b1.delta_r(b2)
        idx_pairs_sorted = ak.argsort(deltaR_unique, axis=1)
        pairs_sorted = pairs[idx_pairs_sorted]

        # Compute the minimum deltaR(b, b), deltaEta(b, b), deltaPhi(b, b) and the invariant mass of the closest b-jet pair
        self.events["deltaRbb_min"] = ak.min(deltaR, axis=1)
        self.events["deltaEtabb_min"] = ak.min(deltaEta, axis=1)
        self.events["deltaPhibb_min"] = ak.min(deltaPhi, axis=1)
        # Map numeric provenance labels to names for clarity        
        self.events["mbb"] = (self.events["BJetGood"][pairs_sorted.slot0] + self.events["BJetGood"][pairs_sorted.slot1]).mass

        
