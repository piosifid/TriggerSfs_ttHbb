import numpy as np
import awkward as ak
from pocket_coffea.lib.objects import (
    lepton_selection,
    jet_selection,
    btagging,
)
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from tthbb_fh.lib.objects.leptons import electron_veto_selection
from pocket_coffea.lib.hist_manager import Axis


class ttHbbFullyHadronicProcessor(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)

        
    def define_custom_axes_extra(self):
        # Add 'era' axis for data samples only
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
        '''
        The ttHbb processor cleans
          - Electrons
          - Muons
          - Jets -> JetGood
          - BJet -> BJetGood

        '''
        # Include the supercluster pseudorapidity variable
        electron_etaSC = self.events.Electron.eta + self.events.Electron.deltaEtaSC
        self.events["Electron"] = ak.with_field(
            self.events.Electron, electron_etaSC, "etaSC"
        )
        # Build masks for selection of muons, electrons, jets and b-jets
        self.events["MuonGood"] = lepton_selection(self.events, "Muon", self.params)
        self.events["ElectronGood"] = electron_veto_selection(
            self.events, "Electron", self.params
        )
        leptons = ak.with_name(
            ak.concatenate((self.events.MuonGood, self.events.ElectronGood), axis=1),
            name='PtEtaPhiMCandidate',
        )
        self.events["LeptonGood"] = leptons[ak.argsort(leptons.pt, ascending=False)]

        self.events["JetGood"], self.jetGoodMask = jet_selection(
            self.events, "Jet", self.params,
            self._year, leptons_collection="LeptonGood"
        )

        self.events["BJetGood"] = btagging(
            self.events["JetGood"],
            self.params.btagging.working_point[self._year],
            wp=self.params.object_preselection.Jet.btag.wp
        )

        if self._isMC:
            self.events["higgs"] = self.events.LHEPart[(self.events.LHEPart.status==1)&(self.events.LHEPart.pdgId==25)]

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_after_presel(variation=variation)

        self.events["JetGood"] = ak.with_field(
            self.events["JetGood"], abs(self.events["JetGood"]["eta"]), "abseta"
        )
        #self.events["JetGoodSixth"] = ak.with_field(
        #    self.events["JetGoodSixth"], abs(self.events["JetGoodSixth"]["eta"]), "abseta"
        #)

        if self._isMC:
            self.events["nJetGoodLightFlavour"] = ak.sum(
                self.events.JetGood.hadronFlavour == 0, axis=1
            )
            self.events["nJetGoodCFlavour"] = ak.sum(
                self.events.JetGood.hadronFlavour == 4, axis=1
            )
            self.events["nJetGoodBFlavour"] = ak.sum(
                self.events.JetGood.hadronFlavour == 5, axis=1
            )

            # broadcast self.events.nJetGoodBFlavour to JetGood collection so that we can use it in histograms
            self.events["JetGood"] = ak.with_field(
                self.events["JetGood"], ak.broadcast_arrays(self.events["nJetGoodBFlavour"], self.events["JetGood"]["pt"])[0], "nBJetTrue"
            )
