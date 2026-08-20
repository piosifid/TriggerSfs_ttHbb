import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.jets import btagging
from pocket_coffea.lib.leptons import lepton_selection_loose, lepton_selection_mvaTTH
from custom_cut_functions import btagging_custom, custom_jet_selection
from custom_weights import *
import correctionlib

class btagSFfixedWP(ttHbbBaseProcessor):
    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        self.isRun3 = True if self.params["run_period"]=='Run3' else False

    def apply_object_preselection(self, variation):
        super().apply_object_preselection(variation=variation)

        # jet id correction for nanoAOD v12 (it gets fixed for 2024 because of v15)
        if self._year in ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']:
            self.events["JetGood"], self.jetGoodMask = custom_jet_selection(
                self.events, "Jet", self.params,
                self._year, leptons_collection="LeptonGood"
            )
            
        self.events["ElectronGood"] = lepton_selection_mvaTTH(self.events, "Electron", self.params)
        self.events["MuonGood"] = lepton_selection_mvaTTH(self.events, "Muon", self.params)
        leptons = ak.with_name(
            ak.concatenate((self.events.MuonGood, self.events.ElectronGood), axis=1),
            name='PtEtaPhiMCandidate',
        )
        self.events["LeptonGood"] = leptons[ak.argsort(leptons.pt, ascending=False)]

        # define loose leptons for fake rate studies (anti-tight ID region) 
        self.events["ElectronLoose"] = lepton_selection_loose(self.events, "Electron", self.params)
        self.events["MuonLoose"] = lepton_selection_loose(self.events, "Muon", self.params)
        leptons_loose = ak.with_name(
            ak.concatenate((self.events.MuonLoose, self.events.ElectronLoose), axis=1),
            name='PtEtaPhiMCandidate',
        )
        self.events["LeptonLoose"] = leptons_loose[ak.argsort(leptons_loose.pt, ascending=False)]

    def count_objects(self, variation):
        super().count_objects(variation=variation)
        self.events["nMuonLoose"] = ak.num(self.events.MuonLoose)
        self.events["nElectronLoose"] = ak.num(self.events.ElectronLoose)
        self.events["nLeptonLoose"] = (
            self.events["nMuonLoose"] + self.events["nElectronLoose"]
        )

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_after_presel(variation=variation)

        self.events["JetGood"] = ak.with_field(
            self.events["JetGood"], abs(self.events["JetGood"]["eta"]), "abseta"
        )

        # prescale scale factors for data for inclusive region in lepton fakes studies
        if self._isMC == False:
            sf_data = sf_trigger_prescale_data(self.params, self.events, self._year, self._sample, self._isMC)
            field_name = "SFdata_" + self._sample
            self.events[field_name] = sf_data

        if self._year in ['2022_preEE','2022_postEE','2023_preBPix','2023_postBPix']:
            bTaggers =  ["btagDeepFlavB", "btagPNetB", "btagRobustParTAK4B"]
            bTaggerCorrlibNames =  ["deepJet", "particleNet", "robustParticleTransformer"]
        elif self._year == "2024":
            bTaggers =  ["btagUParTAK4B"]
            bTaggerCorrlibNames =  ["UParTAK4"]

        cset = correctionlib.CorrectionSet.from_file(self.params["jet_scale_factors"]["btagSF"][self._year]["file"])
        for btagName, btagAlgo in zip(bTaggerCorrlibNames, bTaggers):
            for wp in ["L", "M", "T"]: #, "XT", "XXT"]:
                fieldName = "BJetGood_"+btagName+"_"+wp 
                wp_value = cset[btagName+"_wp_values"].evaluate(wp)
                self.events[fieldName] = btagging_custom(
                    self.events["JetGood"], btagAlgo, wp_value
                )