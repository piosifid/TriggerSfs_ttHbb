import awkward as ak
import numpy as np
from pocket_coffea.workflows.tthbb_base_processor import ttHbbBaseProcessor
from pocket_coffea.lib.deltaR_matching import metric_eta, metric_phi
from pocket_coffea.lib.deltaR_matching import object_matching
from pocket_coffea.lib.parton_provenance import get_partons_provenance_ttHbb_dileptonic, get_partons_provenance_ttbb4F, get_partons_provenance_tt5F
from common_config.common_functions.parton_provenance_functions_DL import get_spanet_idc_DL
# from common_config.common_functions.basic_histo_config_DL import basic_DL_histograms
# from common_config.common_cuts.dileptonic_presel_functions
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
        spanet_idc = get_spanet_idc_DL(self.events, 25)
        self.events["SPANetIdc"] = spanet_idc
        # print(spanet_idc[:]["Idx_X_b1"])
        # b1H_idx = spanet_idc[:]["Idx_X_b1"]
        # b2H_idx = spanet_idc[:]["Idx_X_b2"]
        # mask_h_reco = (b1H_idx>-1) & (b2H_idx>-1)
        # b1H_idx, b2H_idx = b1H_idx[mask_h_reco], b2H_idx[mask_h_reco]

        # jets_reco = self.events[mask_h_reco]["JetGood"]
        # print(b1Hreco["pt"])
        # b1Hreco = jets_reco[np.arange(len(jets_reco)), b1H_idx]
        # b2Hreco = jets_reco[np.arange(len(jets_reco)), b2H_idx]
        # mHreco = (b1Hreco+b2Hreco).mass
        # print(mHreco)
        # print(sum(mask_h_reco))
        # mHreco = np.where(mask_h_reco, mHreco, -1)
        # print(mHreco)
        # self.events["mX_reco"] = mHreco
        # print(self.events[mask_h_reco]["JetGood"]["pt"])
        jets = self.events["JetGood"]
        j_flat, nj = ak.flatten(jets), ak.num(jets)
            # Use UParTAK4 regression
        pt_raw_corr='UParTAK4RegPtRawCorr'
        pt_raw_corr_neutrino='UParTAK4RegPtRawCorrNeutrino'
        btag_b='btagUParTAK4B'
        btag_cvl='btagUParTAK4CvL'
        # do_plus_neutrino = "PlusNeutrino" in jet_type

        # Check if required fields exist
        required_fields = ['rawFactor', pt_raw_corr, pt_raw_corr_neutrino, btag_b, btag_cvl]
        missing_fields = [field for field in required_fields if field not in j_flat.fields]

        if missing_fields:
            # If required fields are missing, raise an error
            raise ValueError(f"Missing required fields for regression: {', '.join(missing_fields)}. " +
                             "Please ensure the jets collection contains the necessary fields for regression.")

        # Obtain the regressed PT and Mass
        reg_j_pt = (
            j_flat["pt"]
            * (1 - j_flat["rawFactor"])
            * j_flat[pt_raw_corr]
        )
        reg_nu_j_pt = (
            j_flat["pt"]
            * (1 - j_flat["rawFactor"])
            * j_flat[pt_raw_corr]
            * j_flat[pt_raw_corr_neutrino]
        )
        reg_j_mass = (
            j_flat["mass"]
            * (1 - j_flat["rawFactor"])
            * j_flat[pt_raw_corr]
        )
        reg_nu_j_mass = (
            j_flat["mass"]
            * (1 - j_flat["rawFactor"])
            * j_flat[pt_raw_corr]
            * j_flat[pt_raw_corr_neutrino]
        )

        wp = self.params.object_preselection.Jet.btag.wp
        cut_btagB = self.params.btagging.working_point[self._year]["btagging_WP"][wp],
        
        # Select which jets to apply the regression to (cuts are provided via parameter yaml)
        reg_mask = (j_flat[btag_b] >= cut_btagB)
        reg_mask = True

        # Apply regression only to jets where the regression is not 0
        reg_mask = (reg_mask) & (j_flat[pt_raw_corr] != 0) & (j_flat[pt_raw_corr_neutrino] != 0)

        # WARNING: Keeping both regressed and not regressed jets
        # can lead to issues if the regression is applied on only
        # part of the jets because the JEC should be applied ONLY
        # to the jets that have the regression applied.
        # This is why we throw away the jets that do not have the regression applied

        # An alternative is to apply the regression only to the jets that have the regression applied
        # but then the JEC would be wrong for these jets
        # Apply regression where mask is True, keep original values otherwise
        new_j_pt_flat = ak.where(reg_mask, reg_j_pt, j_flat['pt'])
        # print(new_j_pt_flat)
        # new_j_pt_flat = ak.mask(reg_j_pt, reg_mask)
        # print(new_j_pt_flat)
        new_j_pt = ak.unflatten(new_j_pt_flat, nj)

        new_j_mass_flat = ak.where(reg_mask, reg_j_mass, j_flat['mass'])
        # new_j_mass_flat = ak.mask(reg_j_mass, reg_mask)
        new_j_mass = ak.unflatten(new_j_mass_flat, nj)

        new_nu_j_pt_flat = ak.where(reg_mask, reg_nu_j_pt, j_flat['pt'])
        # new_nu_j_pt_flat = ak.mask(reg_nu_j_pt, reg_mask)
        new_nu_j_pt = ak.unflatten(new_nu_j_pt_flat, nj)

        new_nu_j_mass_flat = ak.where(reg_mask, reg_nu_j_mass, j_flat['mass'])
        # new_nu_j_mass_flat = ak.mask(reg_nu_j_mass, reg_mask)
        new_nu_j_mass = ak.unflatten(new_nu_j_mass_flat, nj)

        # Update the raw factor to 0 for the jets where regression is applied
        # because the regressed pt is the new pt raw
        # new_raw_factor_flat = ak.where(reg_mask, 0, j_flat['rawFactor'])
        # new_raw_factor_flat = ak.mask(ak.zeros_like(j_flat['rawFactor']), reg_mask)
        # new_raw_factor = ak.unflatten(new_raw_factor_flat, nj)

        # Replace the PT and Mass variables in the original jets collection
        # reg_mask_unflatten=ak.unflatten(reg_mask, nj)
        # jets_regressed=ak.mask(jets, reg_mask_unflatten)
        self.events["JetGood"] = ak.with_field(self.events["JetGood"], new_j_pt, 'pt_reg')
        self.events["JetGood"] = ak.with_field(self.events["JetGood"], new_j_mass, 'mass_reg')
        self.events["JetGood"] = ak.with_field(self.events["JetGood"], new_nu_j_pt, 'pt_reg_nu')
        self.events["JetGood"] = ak.with_field(self.events["JetGood"], new_nu_j_mass, 'mass_reg_nu')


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