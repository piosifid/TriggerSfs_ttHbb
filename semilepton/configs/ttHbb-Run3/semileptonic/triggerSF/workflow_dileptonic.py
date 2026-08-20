import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.workflows.base import BaseProcessorABC
from pocket_coffea.lib.objects import btagging, get_dilepton, jet_selection, lepton_selection_promptMVA
from pocket_coffea.lib.xgboost_evaluator import MuonMVAEvaluator, ElectronMVAEvaluator
from pocket_coffea.lib.hist_manager import Axis


class ttHbb_btagSF_promptMVA(BaseProcessorABC):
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
        super().apply_object_preselection(variation=variation)
   
        # prefiltering the collection
        if self._year in ["2022_preEE", "2022_postEE", "2023_preBPix", "2023_postBPix"]:
            self.promptMVA_electron_evaluator = ElectronMVAEvaluator(self.params.lepton_scale_factors.electron_sf.promptMVA_jsons[self._year].model_weights)

            # Using the selectin function just to get the prelection mask. 
            # now applying directly the mask to be able to define the good electron mask on the full collection
            _, presel_ele_mask = lepton_selection_promptMVA(self.events, "Electron", self.params, self._year, apply_mva_cut=False)  
            # the presel mask is passed to the evaluator to speed up the evaluation
            promptMVA_ele = self.promptMVA_electron_evaluator.evaluate(self.events["Electron"], self.events["Jet"], mask=presel_ele_mask)
            branch_name = self.params.object_preselection.Electron.id[self._year]
            self.events["Electron"] = ak.with_field(self.events["Electron"], promptMVA_ele, branch_name)
            # the mask is then compute for the full collection
            ele_pass_id = self.events["Electron"][branch_name] > self.params.object_preselection.Electron.mva_wp[self._year]
            self.events["ElectronGood"] = self.events["Electron"][ele_pass_id]
            good_electron_mask = presel_ele_mask & ele_pass_id

            # loading the promptMVA evaluators
            self.promptMVA_muon_evaluator = MuonMVAEvaluator(self.params.lepton_scale_factors.muon_sf.promptMVA_jsons[self._year].model_weights)
      
            _, presel_muon_mask = lepton_selection_promptMVA(self.events, "Muon", self.params, self._year, apply_mva_cut=False)
            promptMVA_muon = self.promptMVA_muon_evaluator.evaluate(self.events["Muon"], self.events["Jet"], mask=presel_muon_mask)
            branch_name = self.params.object_preselection.Muon.id[self._year]
            self.events["Muon"] = ak.with_field(self.events["Muon"], promptMVA_muon, branch_name)
            mu_pass_id = self.events["Muon"][branch_name] > self.params.object_preselection.Muon.mva_wp[self._year]
            self.events["MuonGood"] = self.events["Muon"][mu_pass_id]
            good_muon_mask = presel_muon_mask & mu_pass_id
        
        else:
            self.events["ElectronGood"], good_electron_mask = lepton_selection_promptMVA(self.events, "Electron", 
                                            self.params, self._year, apply_mva_cut=True, 
                                            mva_var=self.params.object_preselection.Electron.id[self._year])
            
            self.events["MuonGood"], good_muon_mask = lepton_selection_promptMVA(self.events, "Muon", 
                                            self.params, self._year, apply_mva_cut=True, 
                                            mva_var=self.params.object_preselection.Muon.id[self._year])
        # Add supercluster eta to ElectronGood for trigger SF binning
        self.events["ElectronGood"] = ak.with_field(
            self.events["ElectronGood"],
            self.events["ElectronGood"].eta + self.events["ElectronGood"].deltaEtaSC,
            "etaSC"
        )
        # now we look for electrons passing a veto cut, but not passing the good lepton cut
        mask_veto_ele =  ((self.events["Electron"].pt >= self.params.object_preselection.Electron.pt) &
                        (abs(self.events["Electron"].eta) < 2.5) & 
                        (~good_electron_mask) & 
                        (self.events["Electron"].cutBased >= self.params.object_preselection.Electron.veto_wp)
                        )
        

        # now we look for muons passing a veto cut, but not passing the good lepton cut
        mask_veto_muon = ((self.events["Muon"].pt >= self.params.object_preselection.Muon.pt) &
                        (abs(self.events["Muon"].eta) < 2.4) &
                        (~good_muon_mask) &
                        (self.events["Muon"].looseId == True) 
                        )

        leptons = ak.with_name(
            ak.concatenate((self.events.MuonGood, self.events.ElectronGood), axis=1),
            name='PtEtaPhiMCandidate',
        )

        self.events["nElectronVeto"] = ak.num(self.events["Electron"][mask_veto_ele], axis=1)
        self.events["nMuonVeto"] = ak.num(self.events["Muon"][mask_veto_muon], axis=1)

        self.events["LeptonGood"] = leptons[ak.argsort(leptons.pt, ascending=False)]
        self.events["nLeptonVeto"] = self.events["nElectronVeto"] + self.events["nMuonVeto"]

        self.events["JetGood"], self.jetGoodMask = jet_selection(
            self.events, "Jet", self.params,
            self._year, leptons_collection="LeptonGood"
        )
        self.events["BJetGood"] = btagging(
            self.events["JetGood"],
            self.params.btagging.working_point[self._year],
            wp=self.params.object_preselection.Jet.btag.wp
        )
        # MET xy correction
        #met_pt_corr, met_phi_corr = met_xy_correction(self.params, self.events, "MET", self._year, self._era)

        self.events["LightJetGood"] = btagging(
            self.events["JetGood"],
            self.params.btagging.working_point[self._year],
            wp=self.params.object_preselection.Jet["btag"]["wp"],
            veto=True
        )
        
        self.events["ll"] = get_dilepton(
            self.events.ElectronGood, self.events.MuonGood
        )
        
    def count_objects(self, variation):
        self.events["nMuonGood"] = ak.num(self.events.MuonGood)
        self.events["nElectronGood"] = ak.num(self.events.ElectronGood)
        self.events["nLeptonGood"] = (
            self.events["nMuonGood"] + self.events["nElectronGood"]
        )
        #self.events["nPhotonGood"] = ak.num(self.events.PhotonGood)
        self.events["nJetGood"] = ak.num(self.events.JetGood)
        self.events["nBJetGood"] = ak.num(self.events.BJetGood)
    def define_common_variables_before_presel(self, variation):
        super().define_common_variables_before_presel(variation=variation)

        self.events["JetGood_Ht"] = ak.sum(abs(self.events.JetGood.pt), axis=1)
        self.events["BJetGood_Ht"] = ak.sum(abs(self.events.BJetGood.pt), axis=1)
        self.events["LightJetGood_Ht"] = ak.sum(abs(self.events.LightJetGood.pt), axis=1)

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_after_presel(variation=variation)

        self.events["JetGood"] = ak.with_field(
            self.events["JetGood"], abs(self.events["JetGood"]["eta"]), "abseta")