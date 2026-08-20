# Taken from https://gitlab.cern.ch/ttH/pocketcoffea-tth-configs/-/blob/main/configs/ttHbb-Run3/semileptonic/SL_btag_fixedWP/CustomWeights.py?ref_type=heads

import os
import re
from collections import defaultdict
import numpy as np
import awkward as ak
import correctionlib

from pocket_coffea.lib.weights.weights import WeightWrapper, WeightLambda, WeightData, WeightDataMultiVariation
from tthbb_fh.lib.cuts.custom_cut_functions import eq_genTtbarId_100
from tthbb_fh.lib.objects.btagging import validate_efficiency_map, correctionlib_keys


SF_top_pt = WeightLambda.wrap_func(
    name="sf_top_pt",
    function=lambda params, metadata, events, size, shape_variations:
            get_sf_top_pt(events["GenPart"]),
    has_variations=True
    )

class SF_btag_fixed_wp(WeightWrapper):
    name = "sf_btag_fixed_wp"
    has_variations = True
    
    def __init__(self, params, metadata):
        super().__init__(params, metadata)
        self.params = params
        self.metadata = metadata
        self._variations = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]]["comb"] #+ params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]]["light"]
        
    def compute(self, events, size, shape_variation):
        
        if shape_variation == "nominal":
            nominal, variations, up_var, down_var = get_sf_btag_fixed_wp(
                self.params, 
                events.JetGood, 
                self.metadata["year"], 
                self.metadata["sample"], 
                return_variations=True
            )
            return WeightDataMultiVariation(
                name = self.name,
                nominal = nominal,
                variations = variations,
                up = up_var,
                down = down_var
            )
        else:
            return WeightData(
                name = self.name, 
                nominal = get_sf_btag_fixed_wp(
                    self.params, 
                    events.JetGood, 
                    self.metadata["year"], 
                    self.metadata["sample"], 
                    return_variations=False
                )
            )

SF_btag_fixed_wp_lamb = WeightLambda.wrap_func(
    name="sf_btag_fixed_wp_lamb",
    function=lambda params, metadata, events, size, shape_variations:
            get_sf_btag_fixed_wp(params, events.JetGood, metadata["year"], metadata["sample"], events.event),
    has_variations=True
    )

class SF_btag_fixed_multiple_wp(WeightWrapper):
    name = "sf_btag_fixed_multiple_wp"
    has_variations = True
    
    def __init__(self, params, metadata):
        super().__init__(params, metadata)
        self.params = params
        self.metadata = metadata
        sf_collection = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]]["sf_collection_to_use"]
        self._variations = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]][sf_collection]
        
    def compute(self, events, size, shape_variation):
        
        if shape_variation == "nominal":
            nominal, variations, up_var, down_var = get_sf_btag_fixed_multiple_wp(
                self.params, 
                events.JetGood, 
                self.metadata["year"], 
                self.metadata["sample"], 
                return_variations=True
            )
            return WeightDataMultiVariation(
                name = self.name,
                nominal = nominal,
                variations = variations,
                up = up_var,
                down = down_var
            )
        else:
            return WeightData(
                name = self.name, 
                nominal = get_sf_btag_fixed_multiple_wp(
                    self.params, 
                    events.JetGood, 
                    self.metadata["year"], 
                    self.metadata["sample"], 
                    return_variations=False
                )
            )

SF_btag_fixed_multiple_wp_lamb = WeightLambda.wrap_func(
    name="sf_btag_fixed_multiple_wp_lamb",
    function=lambda params, metadata, events, size, shape_variations:
            get_sf_btag_fixed_multiple_wp(params, events.JetGood, metadata["year"], metadata["sample"], events.event),
    has_variations=True
    )


def get_SF_btag_fixed_multiple_wp_bysample(sample_group : str):
    '''
    Factory that builds a `WeightWrapper` subclass computing the multiple-WP
    b-tag SF using the efficiency map for a specific sample group (e.g.
    "ttB", "ttC", "ttLF"), regardless of the parent sample being processed.

    Use case: ttbar samples are split into ttB/ttC/ttLF subsamples that each
    require a different b-tag efficiency map. PocketCoffea's WeightWrapper
    only sees the parent sample name in metadata, so we instantiate one
    WeightWrapper per subsample group and route each via the `bysample`
    weights config to the matching `f"{parent}__{subsample}"` entry.

    The returned class has `.name = f"sf_btag_fixed_multiple_wp_{sample_group}"`
    so it can be referenced from the config as a string.
    '''

    class _SF_btag_fixed_multiple_wp_bysample(WeightWrapper):
        name = f"sf_btag_fixed_multiple_wp_{sample_group}"
        has_variations = True

        def __init__(self, params, metadata):
            super().__init__(params, metadata)
            self.params = params
            self.metadata = metadata
            sf_collection = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]]["sf_collection_to_use"]
            self._variations = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]][sf_collection]

        def compute(self, events, size, shape_variation):
            if shape_variation == "nominal":
                nominal, variations, up_var, down_var = get_sf_btag_fixed_multiple_wp(
                    self.params,
                    events.JetGood,
                    self.metadata["year"],
                    self.metadata["sample"],
                    return_variations=True,
                    sample_group=sample_group,
                )
                return WeightDataMultiVariation(
                    name=self.name,
                    nominal=nominal,
                    variations=variations,
                    up=up_var,
                    down=down_var,
                )
            else:
                return WeightData(
                    name=self.name,
                    nominal=get_sf_btag_fixed_multiple_wp(
                        self.params,
                        events.JetGood,
                        self.metadata["year"],
                        self.metadata["sample"],
                        return_variations=False,
                        sample_group=sample_group,
                    ),
                )

    _SF_btag_fixed_multiple_wp_bysample.__name__ = f"SF_btag_fixed_multiple_wp_{sample_group}"
    _SF_btag_fixed_multiple_wp_bysample.__qualname__ = _SF_btag_fixed_multiple_wp_bysample.__name__
    return _SF_btag_fixed_multiple_wp_bysample


# Pre-built per-subsample weight classes for ttbar (TTto4Q, TTtoLNu2Q,
# TTBBto4Q_4FS, TTBBtoLNu2Q_4FS) split into ttB / ttC / ttLF.
SF_btag_fixed_multiple_wp_ttB = get_SF_btag_fixed_multiple_wp_bysample("ttB")
SF_btag_fixed_multiple_wp_ttC = get_SF_btag_fixed_multiple_wp_bysample("ttC")
SF_btag_fixed_multiple_wp_ttLF = get_SF_btag_fixed_multiple_wp_bysample("ttLF")


def get_sf_top_pt(part):
    part = part[~ak.is_none(part.parent, axis=1)]
    part = part[part.hasFlags("isLastCopy")]
    part = part[abs(part.pdgId) == 6]
    part = part[ak.argsort(part.pdgId, ascending=False)]
    arg = {
        "a": 0.103,
        "b": -0.0118, 
        "c": -0.000134,
        "d": 0.973
    }
    top_weight = arg["a"] * np.exp(arg["b"] * part.pt[:,0]) + arg["c"] * part.pt[:,0] + arg["d"]
    antitop_weight = arg["a"] * np.exp(arg["b"] * part.pt[:,1]) + arg["c"] * part.pt[:,1] + arg["d"]
    weight = np.sqrt(ak.prod([top_weight, antitop_weight], axis=0))
    # for i in range(10):
        # print("Top pt: {},   Top SF: {},   AntiTop pt :  {},   AntiTop SF: {}".format(part.pt[i,0], top_weight[i], part.pt[i,1], antitop_weight[i]))
    return weight, np.zeros(np.shape(weight)), ak.copy(weight)

def compute_btag_event_weight_multi_wp(
        jets : ak.Array,
        btag_algo : str,
        sf_corr_set : correctionlib.CorrectionSet,
        efficiency_map : correctionlib.Correction,
        working_points : list,
        variation_heavy : str,
        variation_light : str,
        ignore_warnings : bool = False
    ) -> ak.Array:
    '''
    Core function: computes the per-event btag SF weight for an arbitrary number of working points.
    See BTV POG twiki: https://btv-wiki.docs.cern.ch/PerformanceCalibration/fixedWPSFRecommendations/#scale-factor-recommendations-for-event-reweighting

    The WPs must be ordered from loosest to tightest, e.g. ["L", "M", "T"] or ["L", "M", "T", "XT", "XXT"].
    The per-event weight is the product of per-jet factors, where each jet falls into one of N+1 bins:
      - Fails loosest WP:           factor = (1 - eps_0)
      - Passes WP[k] but fails WP[k+1] (intermediate bins k=0..N-2): factor = (eps_k - eps_{k+1})
      - Passes tightest WP:         factor = eps_{N-1}
    The SF weight is the ratio of the DATA product to the MC product.

    Args:
        jets: awkward array of jet collection
        btag_algo: str, NanoAOD branch name for the btag discriminator, e.g. "btagUParTAK4B"
        sf_corr_set: correctionlib.CorrectionSet containing the SF corrections.
            The heavy-flavor SF is extracted with key f"{btag_algo}_comb",
            the light-flavor SF with key f"{btag_algo}_light",
            and the WP threshold values with key f"{btag_algo}_wp_values".
        efficiency_map: correctionlib.Correction for MC btag efficiency.
            Call efficiency_map.evaluate(wp, jetflav, jetabseta, jetpt) directly.
        working_points: list of WP names ordered loosest to tightest, e.g. ["L", "M", "T"]
        variation_heavy: str, name of the heavy-flavor variation
        variation_light: str, name of the light-flavor variation
        ignore_warnings: bool, if True, ignore warnings about zero or negative efficiencies and SFs (for testing purposes)

    Returns:
        per-event btag SF weight array
    '''

    # Extract SF corrections and WP values from the CorrectionSet
    btag_algo_key = correctionlib_keys.get(btag_algo, None)
    if btag_algo_key is None:
        raise ValueError(f"Btag algorithm {btag_algo} not recognized! Available algorithms: {list(correctionlib_keys.keys())}")
    sf_heavy = sf_corr_set[f"{btag_algo_key}_comb"]
    sf_light = sf_corr_set[f"{btag_algo_key}_light"]
    wp_values_corr = sf_corr_set[f"{btag_algo_key}_wp_values"]
    wp_values = {wp: wp_values_corr.evaluate(wp) for wp in working_points}
    # Sort wp_values and working_points by increasing WP threshold (loosest to tightest)
    wp_values = dict(sorted(wp_values.items(), key=lambda item: item[1]))
    working_points = list(wp_values.keys())

    # Flatten jet kinematics
    jetpt = ak.flatten(jets["pt"])
    jetabseta = abs(ak.flatten(jets["eta"]))
    jetflav = ak.flatten(jets["hadronFlavour"])
    jetcounts = ak.num(jets["pt"])

    # Separate heavy and light flavors
    heavy_mask = jets["hadronFlavour"] > 3
    light_mask = jets["hadronFlavour"] < 4

    jetpt_heavy = ak.flatten(jets["pt"][heavy_mask])
    jetabseta_heavy = abs(ak.flatten(jets["eta"][heavy_mask]))
    jetflav_heavy = ak.flatten(jets["hadronFlavour"][heavy_mask])

    jetpt_light = ak.flatten(jets["pt"][light_mask])
    jetabseta_light = abs(ak.flatten(jets["eta"][light_mask]))
    jetflav_light = ak.flatten(jets["hadronFlavour"][light_mask])

    # Per-WP: compute MC efficiency, SF, DATA efficiency
    effi_MC = {}
    effi_DATA = {}

    # Validate that the efficiency_map has the expected signature
    validate_efficiency_map(efficiency_map)

    for i, wp in enumerate(working_points):
        effi_MC[wp] = ak.unflatten(
            efficiency_map.evaluate(wp, jetflav, jetabseta, jetpt),
            counts=jetcounts
        )

        sf_light_flat = sf_light.evaluate(
            variation_light, wp, jetflav_light, jetabseta_light, jetpt_light
        )
        sf_heavy_flat = sf_heavy.evaluate(
            variation_heavy, wp, jetflav_heavy, jetabseta_heavy, jetpt_heavy
        )
        sf_flat = ak.to_numpy(ak.copy(jetpt))
        sf_flat[jetflav > 3] = sf_heavy_flat
        sf_flat[jetflav < 4] = sf_light_flat
        sf_DATA_MC = ak.unflatten(sf_flat, jetcounts)

        effi_DATA[wp] = sf_DATA_MC * effi_MC[wp]

    # Build per-jet factors for MC and DATA, then compute per-event product.
    # For N WPs ordered loosest (working_points[0]) to tightest (working_points[-1]):
    #   - Jets failing loosest WP:             factor = (1 - eps_0)
    #   - Jets in intermediate bin k (k=0..N-2),
    #     i.e. passing wp[k] but failing wp[k+1]: factor = (eps_k - eps_{k+1})
    #   - Jets passing tightest WP:            factor = eps_{N-1}

    disc = jets[btag_algo]
    pass_wp = {wp: disc > wp_values[wp] for wp in working_points}

    # Collect per-jet factors as list of jagged arrays, then concatenate
    p_MC_terms = []
    p_DATA_terms = []

    # 1) Jets passing the tightest WP
    tightest = working_points[-1]
    mask_tightest = pass_wp[tightest]
    p_MC_terms.append(effi_MC[tightest][mask_tightest])
    p_DATA_terms.append(effi_DATA[tightest][mask_tightest])

    # 2) Jets failing the loosest WP
    loosest = working_points[0]
    mask_fail_loosest = ~pass_wp[loosest]
    p_MC_term = (1 - effi_MC[loosest])[mask_fail_loosest]
    p_DATA_term = (1 - effi_DATA[loosest])[mask_fail_loosest]
    if ak.any(ak.any(p_DATA_term < 0, axis=1)) and not ignore_warnings:
        #print("Warning: DATA efficiency exceeding 1 encountered for jets failing the loosest WP! Please check the SFs and efficiencies for the given variation. Heavy variation: {}, Light variation: {}".format(variation_heavy, variation_light))
        #print("Setting the (1-eff_MC) / (1-eff_DATA) factor to 1 (no correction) for jets failing the loosest WP to avoid negative event weights.")
        p_DATA_term = ak.where(p_DATA_term < 0, 1.0, p_DATA_term)
        p_MC_term = ak.where(p_DATA_term < 0, 1.0, p_MC_term)
    p_MC_terms.append(p_MC_term)
    p_DATA_terms.append(p_DATA_term)

    # 3) Intermediate bins: jets passing wp[k] but failing wp[k+1]
    for k in range(len(working_points) - 1):
        wp_lo = working_points[k]
        wp_hi = working_points[k + 1]
        in_bin = pass_wp[wp_lo] & ~pass_wp[wp_hi]
        p_DATA_term = (effi_DATA[wp_lo] - effi_DATA[wp_hi])[in_bin]
        p_MC_term = (effi_MC[wp_lo] - effi_MC[wp_hi])[in_bin]
        if ak.any(ak.any(p_DATA_term < 0, axis=1)) and not ignore_warnings:
            #print("Warning: Negative DATA efficiency difference encountered for intermediate bin between WP {} and WP {}! Please check the SFs and efficiencies for the given variation. Heavy variation: {}, Light variation: {}".format(wp_lo, wp_hi, variation_heavy, variation_light))
            #print("Setting negative DATA efficiency differences to 1 (no correction) to avoid negative event weights.")
            p_DATA_term = ak.where(p_DATA_term < 0, 1.0, p_DATA_term)
            p_MC_term = ak.where(p_DATA_term < 0, 1.0, p_MC_term)
        p_DATA_terms.append(p_DATA_term)
        p_MC_terms.append(p_MC_term)

    # 4) Concatenate all jet factors and extract numerator and denominator
    p_MC = ak.concatenate(p_MC_terms, axis=1)
    p_DATA = ak.concatenate(p_DATA_terms, axis=1)
    p_MC = ak.prod(p_MC, axis=-1)
    p_DATA = ak.prod(p_DATA, axis=-1)

    # 5) Compute SF as ratio of DATA product to MC product
    btag_sf = np.divide(p_DATA, p_MC)

    # Check if the numerator or the denominator are negative
    if not ignore_warnings:
        assert(ak.all(p_MC >= 0)), "Negative MC efficiency product encountered in multiple WP computation! Please check the SFs and efficiencies for the given variation. Heavy variation: {}, Light variation: {}".format(variation_heavy, variation_light)
        assert(ak.all(p_DATA >= 0)), "Negative DATA efficiency product encountered in multiple WP computation! Please check the SFs and efficiencies for the given variation. Heavy variation: {}, Light variation: {}".format(variation_heavy, variation_light)

    ##################################################################################################
    # Here we can add custom code to handle the case of vanishing or negative event weights, e.g. by replacing them with 1 (no correction).
    # For now we just raise an exception if that happens, to catch potential issues with the SFs and efficiencies.
    ##################################################################################################

    # Replace inf or NaN with 1
    finite_mask = np.isfinite(ak.to_numpy(btag_sf))
    btag_sf = ak.where(finite_mask, btag_sf, 1)

    # Check if the event weight is negative
    if not ignore_warnings:
        assert(ak.all(btag_sf >= 0)), "Negative btag SF encountered in multiple WP computation! Please check the SFs and efficiencies for the given variation. Heavy variation: {}, Light variation: {}".format(variation_heavy, variation_light)

    return btag_sf


class _MultiNbjetEfficiencyEvaluator:
    '''
    Mimics the correctionlib.Correction.evaluate signature
        evaluate(wp, jetflav, jetabseta, jetpt) -> per-jet efficiency
    for the case where the efficiency depends on the per-event number of true
    b-jets in addition to (wp, flav, abseta, pt).

    The new b-tag efficiency files store one Correction per nBJetTrue value
    (e.g. ttH_UParTAK4_0b, ttH_UParTAK4_1b, ...). At evaluation time, jets
    are routed to the Correction that matches their event's nBJetTrue value.
    All jets in the same event share the same nBJetTrue (it is broadcast
    per-event then flattened).
    '''

    def __init__(self, eff_maps_by_nb : dict, nbjet_true_flat : ak.Array):
        if not eff_maps_by_nb:
            raise ValueError("eff_maps_by_nb must contain at least one Correction.")
        self.eff_maps_by_nb = eff_maps_by_nb
        self.nbjet_true_flat = ak.to_numpy(nbjet_true_flat)
        ref = next(iter(eff_maps_by_nb.values()))
        # Mimic correctionlib.Correction interface so validate_efficiency_map works
        self.inputs = ref.inputs
        self.name = "multi_nbjet_efficiency_evaluator"

    def evaluate(self, wp, jetflav, jetabseta, jetpt):
        jetflav_np = ak.to_numpy(jetflav)
        jetabseta_np = ak.to_numpy(jetabseta)
        jetpt_np = ak.to_numpy(jetpt)
        eff = np.zeros_like(jetpt_np, dtype=np.float64)
        for nb, corr in self.eff_maps_by_nb.items():
            mask = self.nbjet_true_flat == nb
            if mask.any():
                eff[mask] = corr.evaluate(
                    wp, jetflav_np[mask], jetabseta_np[mask], jetpt_np[mask]
                )
        return eff


def get_sf_btag_fixed_multiple_wp(params, jets, year, sample, return_variations=True, sample_group=None):
    '''
    Compute the multiple-WP b-tag SF event weight using the per-nBJetTrue
    efficiency maps stored in `btag_efficiency_file`.

    The efficiency map for a given sample is selected via `sample_group`:
      - If `sample_group` is provided, it is used directly. This is the path
        used for ttbar subsamples (ttB/ttC/ttLF), where the parent sample
        (TTto4Q, TTtoLNu2Q, ...) does not uniquely identify the efficiency
        map and the subsample-specific weight wrapper supplies the group.
      - Otherwise, it is looked up from `params.btag_efficiency.sample_groups`
        based on `sample`.
    '''
    if sample_group is None:
        sampleGroups = params["btag_efficiency"]["sample_groups"]
        sample_group = ""
        for sampleGroupName, samples in sampleGroups.items():
            if sample in samples:
                sample_group = sampleGroupName
                break
        if sample_group == "":
            raise ValueError(f"ERROR: Sample {sample} does not correspond to any of the given sample groupings!")
    btag_effi_sample_group = sample_group

    paramsBtagSf = params["jet_scale_factors"]["btagSF"][year]
    btag_algo = params["btagging"]["working_point"][year]["btagging_algorithm"]
    sf_file = paramsBtagSf["file"]
    btag_effi_file = paramsBtagSf["btagEfficiencyFile"][btag_algo]

    btag_effi_corr_set = correctionlib.CorrectionSet.from_file(btag_effi_file)
    sf_corr_set = correctionlib.CorrectionSet.from_file(sf_file)

    working_points = paramsBtagSf["multiple_wps"][btag_algo]

    # Discover all efficiency maps for this sample group, indexed by nBJetTrue.
    # New naming scheme: f"{sample_group}_{eff_key}_{nb}b" (e.g. "ttH_UParTAK4_3b")
    eff_key = correctionlib_keys.get(btag_algo, btag_algo)
    pattern = re.compile(rf"{re.escape(btag_effi_sample_group)}_{re.escape(eff_key)}_(\d+)b$")
    eff_maps_by_nb = {}
    for corr_name in btag_effi_corr_set.keys():
        m = pattern.match(corr_name)
        if m:
            eff_maps_by_nb[int(m.group(1))] = btag_effi_corr_set[corr_name]
    if not eff_maps_by_nb:
        raise KeyError(
            f"No efficiency map for sample group '{btag_effi_sample_group}' "
            f"and algorithm '{eff_key}' found in {btag_effi_file}. "
            f"Available keys: {list(btag_effi_corr_set.keys())}"
        )
    max_available_nbjets = max(eff_maps_by_nb.keys())

    # Per-jet nBJetTrue (broadcast per-event in workflow_btagSF.py). Clamp to
    # the maximum nBJetTrue available in the correctionlib, so events with more
    # true b-jets fall back to the highest-nb map.
    nbjet_true_flat = ak.flatten(jets["nBJetTrue"])
    nbjet_true_flat = ak.where(
        nbjet_true_flat > max_available_nbjets, max_available_nbjets, nbjet_true_flat
    )

    efficiency_map = _MultiNbjetEfficiencyEvaluator(eff_maps_by_nb, nbjet_true_flat)

    if not return_variations:
        return compute_btag_event_weight_multi_wp(
            jets, btag_algo, sf_corr_set, efficiency_map, working_points,
            variation_heavy="central", variation_light="central"
        )

    # Build variation pairs
    btag_variations = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][year]
    heavy_var_name = btag_variations["sf_collection_to_use"]
    light_var_name = btag_variations["light_flavor_name"]
    heavy_variations = btag_variations[heavy_var_name]
    light_variations = btag_variations[light_var_name]

    variation_names = []
    if heavy_variations is None:
        heavyVarUp, heavyVarDown = [], []
    elif len(heavy_variations) <= 1:
        heavyVarUp = ["up"]
        heavyVarDown = ["down"]
        variation_names.append("heavyFlavor")
    else:
        heavyVarUp = ["up_" + var for var in heavy_variations]
        heavyVarDown = ["down_" + var for var in heavy_variations]
        variation_names += list(heavy_variations)

    if light_variations is None:
        lightVarUp, lightVarDown = [], []
    elif len(light_variations) <= 1:
        lightVarUp = ["up"]
        lightVarDown = ["down"]
        variation_names.append("lightFlavor")
    else:
        lightVarUp = ["up_" + var for var in light_variations]
        lightVarDown = ["down_" + var for var in light_variations]
        variation_names += ["lightFlavor_" + var for var in light_variations]

    # Central
    central_sf = compute_btag_event_weight_multi_wp(
        jets, btag_algo, sf_corr_set, efficiency_map, working_points,
        variation_heavy="central", variation_light="central"
    )

    # Up variations
    up_sfs = []
    for light_var, heavy_var in zip(
        ["central" for _ in heavyVarUp] + lightVarUp,
        heavyVarUp + ["central" for _ in lightVarUp]
    ):
        up_sfs.append(compute_btag_event_weight_multi_wp(
            jets, btag_algo, sf_corr_set, efficiency_map, working_points,
            variation_heavy=heavy_var, variation_light=light_var
        ))

    # Down variations
    down_sfs = []
    for light_var, heavy_var in zip(
        ["central" for _ in heavyVarDown] + lightVarDown,
        heavyVarDown + ["central" for _ in lightVarDown]
    ):
        down_sfs.append(compute_btag_event_weight_multi_wp(
            jets, btag_algo, sf_corr_set, efficiency_map, working_points,
            variation_heavy=heavy_var, variation_light=light_var
        ))

    return (central_sf, variation_names, up_sfs, down_sfs)


def sf_btag_fixed_multiple_wp_calibrated(events, params, Jets, year, sample, njets, jetsHt, return_variations=True):

    sampleGroups = {
        "ttH" :  [
                "TTH_Hto2B",
                "TTHtoNon2B"
            ],
        "ttbar" : [
                "TTTo2L2Nu",
                "TTtoLNu2Q"
            ],
        "top" : [
                "TTLL_ML_to50",
                "TTLL_ML_50",
                "TTNuNu",
                "TTLNu",
                "TTZ",
                "singletop",
            ],
        "Vjets" : [
                "WJetsToLNu",
                "ZZ",
                "WW",
                "WZ",
                "DYJetsToLL",
                "DYto2L-2Jets_MLL-10to50",
                "DYto2L-2Jets_MLL-50",
            ]
    }

    btag_effi_sample_group = ""
    for sampleGroupName, sampleGroup in sampleGroups.items():
        if sample in sampleGroup:
            btag_effi_sample_group = sampleGroupName
    if btag_effi_sample_group == "":
        print("WARNING: Sample does not correspond to one of the given sample groupings!")
    
    paramsBtagSf = params["jet_scale_factors"]["btagSF"][year]
    btag_algo = params["btagging"]["working_point"][year]["btagging_algorithm"]
    btag_wps = params["btagging"]["working_point"][year]["btagging_WP"]
    sf_file = paramsBtagSf["file"]
    btag_effi_file = paramsBtagSf["btagEfficiencyFile"][btag_algo]
    cset_calib = correctionlib.CorrectionSet.from_file(
        params.btagSF_calibration[year]["file"]
    )
    corr_calib = cset_calib[params.btagSF_calibration[year]["name"]]

    btag_effi_corr_set = correctionlib.CorrectionSet.from_file(btag_effi_file)
    btag_sf_corr_set = correctionlib.CorrectionSet.from_file(sf_file)

    jetpt = ak.flatten(Jets["pt"])
    jeteta = ak.flatten(Jets["eta"])
    jetflav = ak.flatten(Jets["hadronFlavour"])
    jetcounts = ak.num(Jets["pt"])
    njets = ak.to_numpy(njets)
    jetsHt = ak.to_numpy(jetsHt)

    jetpt_heavy = ak.flatten(Jets["pt"][Jets["hadronFlavour"]>3])
    jeteta_heavy = ak.flatten(Jets["eta"][Jets["hadronFlavour"]>3])
    jetflav_heavy = ak.flatten(Jets["hadronFlavour"][Jets["hadronFlavour"]>3])

    jetpt_light = ak.flatten(Jets["pt"][Jets["hadronFlavour"]<4])
    jeteta_light = ak.flatten(Jets["eta"][Jets["hadronFlavour"]<4])
    jetflav_light = ak.flatten(Jets["hadronFlavour"][Jets["hadronFlavour"]<4])

    if return_variations:
        paramsBtagVar = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][year]        
        btag_sf_name = paramsBtagSf["fixed_wp_name_map"][btag_algo]

        heavy_variations = paramsBtagVar["comb"]
        light_variations = paramsBtagVar["light"]

        variation_names = []
        if heavy_variations == None:
            heavyVarUp,  heavyVarDown = [], []
        if len(heavy_variations)<=1:
            heavyVarUp = ["up"]
            heavyVarDown = ["down"]
            variation_names.append("heavyFlavor")
        else: 
            heavyVarUp = ["up_"+var for var in heavy_variations]
            heavyVarDown = ["down_"+var for var in heavy_variations]
            variation_names += list(heavy_variations)

        if light_variations == None:
            lightVarUp,  lightVarDown = [], []
        if len(light_variations)<=1:
            lightVarUp = ["up"]
            lightVarDown = ["down"]
            variation_names.append("lightFlavor")
        else: 
            lightVarUp = ["up_"+var for var in light_variations]
            lightVarDown = ["down_"+var for var in light_variations]
            variation_names += ["lightFlavor_"+var for var in light_variations]
            
        variationsDict = {
            "central": {
                "light": ["central"],
                "heavy": ["central"],
                "btag_sf": []
            },
            "up": {
                "light": ["central" for var in heavyVarUp]+lightVarUp,
                "heavy": heavyVarUp+["central" for var in lightVarUp],
                "btag_sf": []
            },
            "down": {
                "light": ["central" for var in heavyVarDown]+lightVarDown,
                "heavy": heavyVarDown+["central" for var in lightVarDown],
                "btag_sf": []
            }
        }
    else:
        variationsDict = {
            "central": {
                "light": ["central"],
                "heavy": ["central"],
                "btag_sf": []
            }
        }

    ''' 
    This code works for 3 working points. For more WPs, additional terms need to be added to the formula. For more details check out the BTV POG twiki https://btv-wiki.docs.cern.ch/PerformanceCalibration/fixedWPSFRecommendations/#b-tagging-efficiencies-in-simulation
    '''
    wp_list = ["L", "M", "T"] 
    effi_MC = {}
    effi_DATA_tagged = {}
    effi_DATA_untagged = {}
    Jets_tagged = {}  
    Jets_not_tagged = {}    

    print(list(btag_effi_corr_set.keys()))
    for wp in wp_list:
        # Storing btag efficiencies for MC (taken from the maps previously computed) in different branches of Jets, one for each working point
        effi_MC[wp] = ak.unflatten(
        btag_effi_corr_set[btag_effi_sample_group + "_wp_" + wp].evaluate(jetpt, jeteta, jetflav), 
        counts=jetcounts
    )
        Jets = ak.with_field(Jets, effi_MC[wp], "effi_MC_"+wp)
        effi_DATA_tagged[wp] = {}
        effi_DATA_untagged[wp] = {}
        
        for variationType, variationColl in variationsDict.items():
            effi_DATA_tagged[wp][variationType] = []
            effi_DATA_untagged[wp][variationType] = []
            for variation_light, variation_heavy in zip(variationColl["light"], variationColl["heavy"]):
                sf_light_flat = btag_sf_corr_set[btag_sf_name+"_light"].evaluate(
                    variation_light, 
                    wp, 
                    jetflav_light,
                    abs(jeteta_light), 
                    jetpt_light
                )
                sf_heavy_flat = btag_sf_corr_set[btag_sf_name+"_comb"].evaluate(
                    variation_heavy, 
                    wp, 
                    jetflav_heavy, 
                    abs(jeteta_heavy), 
                    jetpt_heavy
                )
                sf_flat = ak.to_numpy(ak.copy(jetpt))
                sf_flat[jetflav>3] = sf_heavy_flat
                sf_flat[jetflav<4] = sf_light_flat
                sf_DATA_MC = ak.unflatten(sf_flat, jetcounts)

                pass_wp = Jets[btag_algo] > btag_wps[wp]
                Jets_tagged[wp] = Jets[pass_wp]
                Jets_not_tagged[wp] = Jets[~pass_wp]

                effi_data = ak.prod([sf_DATA_MC, effi_MC[wp]], axis=0)

                # Lists of dictionaries containing the efficiencies for the events that passed/didn't pass the WP selection for different wps and variation type (central,up,down)
                effi_DATA_tagged[wp][variationType].append(effi_data[pass_wp])
                effi_DATA_untagged[wp][variationType].append(effi_data[~pass_wp])

    for variationType, variationColl in variationsDict.items():
        for i, (variation_light, variation_heavy) in enumerate(zip(variationColl["light"], variationColl["heavy"])):

            # Note this code is done for multiple WP -> adapt the formula for more wps
            
            # Denominator: MC efficiencies, wp dependent
            p_MC_1 = Jets_tagged[wp_list[-1]]["effi_MC_"+wp_list[-1]]
            p_MC_2 = 1 - Jets_not_tagged[wp_list[0]]["effi_MC_"+wp_list[0]]
            eff_MC_tagged_L = ak.firsts(Jets_tagged[wp_list[0]]["effi_MC_"+wp_list[0]])
            eff_MC_not_tagged_M = ak.firsts(Jets_not_tagged[wp_list[1]]["effi_MC_"+wp_list[1]])
            eff_MC_not_tagged_T = ak.firsts(Jets_not_tagged[wp_list[-1]]["effi_MC_"+wp_list[-1]])
            eff_MC_tagged_M = ak.firsts(Jets_tagged[wp_list[1]]["effi_MC_"+wp_list[1]])
            
            p_MC_3 = [[x] for x in (eff_MC_tagged_L - eff_MC_not_tagged_M)]
            p_MC_4 = [[x] for x in (eff_MC_tagged_M - eff_MC_not_tagged_T)]

            # Numerator: DATA efficiencies, wp and variation dependent
            p_DATA_1 = effi_DATA_tagged[wp_list[-1]][variationType][i]
            p_DATA_2 = 1 - effi_DATA_untagged[wp_list[0]][variationType][i]
            eff_DATA_tagged_L = ak.firsts(effi_DATA_tagged[wp_list[0]][variationType][i])
            eff_DATA_not_tagged_M = ak.firsts(effi_DATA_untagged[wp_list[1]][variationType][i])
            eff_DATA_not_tagged_T = ak.firsts(effi_DATA_untagged[wp_list[-1]][variationType][i])
            eff_DATA_tagged_M = ak.firsts(effi_DATA_tagged[wp_list[1]][variationType][i])
            
            p_DATA_3 = [[x] for x in (eff_DATA_tagged_L - eff_DATA_not_tagged_M)]
            p_DATA_4 = [[x] for x in (eff_DATA_tagged_M - eff_DATA_not_tagged_T)]

            p_MC = ak.concatenate([p_MC_1, p_MC_2, p_MC_3,p_MC_4], axis=1)
            p_DATA = ak.concatenate([p_DATA_1, p_DATA_2, p_DATA_3, p_DATA_4], axis=1)
                            
            p_MC = ak.prod(p_MC, axis=-1)
            p_DATA = ak.prod(p_DATA, axis=-1)
            btag_sf_fixed_wp = np.divide(p_DATA, p_MC)
            
            # Search for inf or None and set the weight to 1 
            finite_mask = np.isfinite(ak.to_numpy(btag_sf_fixed_wp))
            btag_sf_fixed_wp = ak.where(finite_mask, btag_sf_fixed_wp, 1)
            
            var = re.sub(r'^(up|down)_', '', variation_heavy)
            
            # do not apply calibration on ttbar semilep -> dedicated function "ttbar_split_calibration" later that splits in subsamples
            if sample.startswith("TTtoLNu2Q"):
                ones = np.ones(len(btag_sf_fixed_wp))
                variationsDict[variationType]["btag_sf"].append(ones)

            else:
                if variationType == "central":
                    output = btag_sf_fixed_wp*corr_calib.evaluate(sample,
                                                            "nominal",
                                                            njets, jetsHt)

                if (variationType == "up") & (var!= "central"):
                    output = btag_sf_fixed_wp*corr_calib.evaluate(sample, f"sf_btag_fixed_multiple_wp_{var}Up",njets, jetsHt)
                elif (variationType == "down") & (var!= "central") :
                    output = btag_sf_fixed_wp*corr_calib.evaluate(sample,f"sf_btag_fixed_multiple_wp_{var}Down",njets, jetsHt)

                variationsDict[variationType]["btag_sf"].append(output) 
    
    if return_variations:
        return (variationsDict["central"]["btag_sf"][0], 
                variation_names, 
                variationsDict["up"]["btag_sf"], 
                variationsDict["down"]["btag_sf"])
    return variationsDict["central"]["btag_sf"][0]

        
class SF_btag_calibration(WeightWrapper):
    name = "sf_btag_multiplewp_calib"
    has_variations = True
    
    def __init__(self, params, metadata):
        super().__init__(params, metadata)
        self.params = params
        self.metadata = metadata
        self._variations = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]]["comb"]
        self.jet_coll = params.jet_scale_factors.jet_collection.btag
        
    def compute(self, events, size, shape_variation):
        jetsHt = ak.sum(events[self.jet_coll].pt, axis=1)

        if shape_variation == "nominal":
            nominal, variations, up_var, down_var = sf_btag_fixed_multiple_wp_calibrated(
                events,
                self.params, 
                events.JetGood, 
                self.metadata["year"], 
                self.metadata["sample"], 
                events[f"n{self.jet_coll}"],
                jetsHt,
                return_variations=True
            )
            return WeightDataMultiVariation(
                name = self.name,
                nominal = nominal,
                variations = variations,
                up = up_var,
                down = down_var
            )
        else:
            return WeightData(
                name = self.name, 
                nominal = sf_btag_fixed_multiple_wp_calibrated(
                    events,
                    self.params, 
                    events.JetGood, 
                    self.metadata["year"], 
                    self.metadata["sample"], 
                    events[f"n{self.jet_coll}"],
                    jetsHt,
                    return_variations=False
                )
            )

def ttbar_split_calibration(events, params, Jets, year, sample, njets, jetsHt, return_variations=True):

    sampleGroups = {
        "ttbar" : [
                "TTtoLNu2Q"
            ],
    }

    btag_effi_sample_group = ""
    for sampleGroupName, sampleGroup in sampleGroups.items():
        if sample in sampleGroup:
            btag_effi_sample_group = sampleGroupName
    if btag_effi_sample_group == "":
        print("WARNING: Sample does not correspond to one of the given sample groupings!")
    
    paramsBtagSf = params["jet_scale_factors"]["btagSF"][year]
    btag_algo = params["btagging"]["working_point"][year]["btagging_algorithm"]
    btag_wps = params["btagging"]["working_point"][year]["btagging_WP"]
    sf_file = paramsBtagSf["file"]
    btag_effi_file = paramsBtagSf["btagEfficiencyFile"][btag_algo]
    cset_calib = correctionlib.CorrectionSet.from_file(
        params.btagSF_calibration[year]["file"]
    )
    corr_calib = cset_calib[params.btagSF_calibration[year]["name"]]

    btag_effi_corr_set = correctionlib.CorrectionSet.from_file(btag_effi_file)
    btag_sf_corr_set = correctionlib.CorrectionSet.from_file(sf_file)

    jetpt = ak.flatten(Jets["pt"])
    jeteta = ak.flatten(Jets["eta"])
    jetflav = ak.flatten(Jets["hadronFlavour"])
    jetcounts = ak.num(Jets["pt"])
    njets = ak.to_numpy(njets)
    jetsHt = ak.to_numpy(jetsHt)

    jetpt_heavy = ak.flatten(Jets["pt"][Jets["hadronFlavour"]>3])
    jeteta_heavy = ak.flatten(Jets["eta"][Jets["hadronFlavour"]>3])
    jetflav_heavy = ak.flatten(Jets["hadronFlavour"][Jets["hadronFlavour"]>3])

    jetpt_light = ak.flatten(Jets["pt"][Jets["hadronFlavour"]<4])
    jeteta_light = ak.flatten(Jets["eta"][Jets["hadronFlavour"]<4])
    jetflav_light = ak.flatten(Jets["hadronFlavour"][Jets["hadronFlavour"]<4])

    if return_variations:
        paramsBtagVar = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][year]        
        btag_sf_name = paramsBtagSf["fixed_wp_name_map"][btag_algo]

        heavy_variations = paramsBtagVar["comb"]
        light_variations = paramsBtagVar["light"]

        variation_names = []
        if heavy_variations == None:
            heavyVarUp,  heavyVarDown = [], []
        if len(heavy_variations)<=1:
            heavyVarUp = ["up"]
            heavyVarDown = ["down"]
            variation_names.append("heavyFlavor")
        else: 
            heavyVarUp = ["up_"+var for var in heavy_variations]
            heavyVarDown = ["down_"+var for var in heavy_variations]
            variation_names += list(heavy_variations)

        if light_variations == None:
            lightVarUp,  lightVarDown = [], []
        if len(light_variations)<=1:
            lightVarUp = ["up"]
            lightVarDown = ["down"]
            variation_names.append("lightFlavor")
        else: 
            lightVarUp = ["up_"+var for var in light_variations]
            lightVarDown = ["down_"+var for var in light_variations]
            variation_names += ["lightFlavor_"+var for var in light_variations]
            
        variationsDict = {
            "central": {
                "light": ["central"],
                "heavy": ["central"],
                "btag_sf": []
            },
            "up": {
                "light": ["central" for var in heavyVarUp]+lightVarUp,
                "heavy": heavyVarUp+["central" for var in lightVarUp],
                "btag_sf": []
            },
            "down": {
                "light": ["central" for var in heavyVarDown]+lightVarDown,
                "heavy": heavyVarDown+["central" for var in lightVarDown],
                "btag_sf": []
            }
        }
    else:
        variationsDict = {
            "central": {
                "light": ["central"],
                "heavy": ["central"],
                "btag_sf": []
            }
        }

    ''' 
    This code works for 3 working points. For more WPs, additional terms need to be added to the formula. For more details check out the BTV POG twiki https://btv-wiki.docs.cern.ch/PerformanceCalibration/fixedWPSFRecommendations/#b-tagging-efficiencies-in-simulation
    '''
    wp_list = ["L", "M", "T"] 
    effi_MC = {}
    effi_DATA_tagged = {}
    effi_DATA_untagged = {}
    Jets_tagged = {}  
    Jets_not_tagged = {}    

    print(list(btag_effi_corr_set.keys()))
    for wp in wp_list:
        # Storing btag efficiencies for MC (taken from the maps previously computed) in different branches of Jets, one for each working point
        effi_MC[wp] = ak.unflatten(
        btag_effi_corr_set[btag_effi_sample_group + "_wp_" + wp].evaluate(jetpt, jeteta, jetflav), 
        counts=jetcounts
    )
        Jets = ak.with_field(Jets, effi_MC[wp], "effi_MC_"+wp)
        effi_DATA_tagged[wp] = {}
        effi_DATA_untagged[wp] = {}
        
        for variationType, variationColl in variationsDict.items():
            effi_DATA_tagged[wp][variationType] = []
            effi_DATA_untagged[wp][variationType] = []
            for variation_light, variation_heavy in zip(variationColl["light"], variationColl["heavy"]):
                sf_light_flat = btag_sf_corr_set[btag_sf_name+"_light"].evaluate(
                    variation_light, 
                    wp, 
                    jetflav_light,
                    abs(jeteta_light), 
                    jetpt_light
                )
                sf_heavy_flat = btag_sf_corr_set[btag_sf_name+"_comb"].evaluate(
                    variation_heavy, 
                    wp, 
                    jetflav_heavy, 
                    abs(jeteta_heavy), 
                    jetpt_heavy
                )
                sf_flat = ak.to_numpy(ak.copy(jetpt))
                sf_flat[jetflav>3] = sf_heavy_flat
                sf_flat[jetflav<4] = sf_light_flat
                sf_DATA_MC = ak.unflatten(sf_flat, jetcounts)

                pass_wp = Jets[btag_algo] > btag_wps[wp]
                Jets_tagged[wp] = Jets[pass_wp]
                Jets_not_tagged[wp] = Jets[~pass_wp]

                effi_data = ak.prod([sf_DATA_MC, effi_MC[wp]], axis=0)

                # Lists of dictionaries containing the efficiencies for the events that passed/didn't pass the WP selection for different wps and variation type (central,up,down)
                effi_DATA_tagged[wp][variationType].append(effi_data[pass_wp])
                effi_DATA_untagged[wp][variationType].append(effi_data[~pass_wp])
    
    if sample.startswith("TTtoLNu2Q"):
        output_final = {}
        lf_mask = eq_genTtbarId_100(events, params={"genTtbarId": [0]}, year=year, sample=sample)
        cc_mask = eq_genTtbarId_100(events, params={"genTtbarId": [41, 42, 43, 44, 45, 46]}, year=year, sample=sample)
        bb_mask = eq_genTtbarId_100(events, params={"genTtbarId": [51, 52, 53, 54, 55, 56]}, year=year, sample=sample)

        output_by_flavour = defaultdict(dict)
        subsamples = ["ttLF", "ttC", "ttB"]

    for variationType, variationColl in variationsDict.items():
        for i, (variation_light, variation_heavy) in enumerate(zip(variationColl["light"], variationColl["heavy"])):

            # Note this code is done for multiple WP -> adapt the formula for more wps
            
            # Denominator: MC efficiencies, wp dependent
            p_MC_1 = Jets_tagged[wp_list[-1]]["effi_MC_"+wp_list[-1]]
            p_MC_2 = 1 - Jets_not_tagged[wp_list[0]]["effi_MC_"+wp_list[0]]
            eff_MC_tagged_L = ak.firsts(Jets_tagged[wp_list[0]]["effi_MC_"+wp_list[0]])
            eff_MC_not_tagged_M = ak.firsts(Jets_not_tagged[wp_list[1]]["effi_MC_"+wp_list[1]])
            eff_MC_not_tagged_T = ak.firsts(Jets_not_tagged[wp_list[-1]]["effi_MC_"+wp_list[-1]])
            eff_MC_tagged_M = ak.firsts(Jets_tagged[wp_list[1]]["effi_MC_"+wp_list[1]])
               
            p_MC_3 = [[x] for x in (eff_MC_tagged_L - eff_MC_not_tagged_M)]
            p_MC_4 = [[x] for x in (eff_MC_tagged_M - eff_MC_not_tagged_T)]

            # Numerator: DATA efficiencies, wp and variation dependent
            p_DATA_1 = effi_DATA_tagged[wp_list[-1]][variationType][i]
            p_DATA_2 = 1 - effi_DATA_untagged[wp_list[0]][variationType][i]
            eff_DATA_tagged_L = ak.firsts(effi_DATA_tagged[wp_list[0]][variationType][i])
            eff_DATA_not_tagged_M = ak.firsts(effi_DATA_untagged[wp_list[1]][variationType][i])
            eff_DATA_not_tagged_T = ak.firsts(effi_DATA_untagged[wp_list[-1]][variationType][i])
            eff_DATA_tagged_M = ak.firsts(effi_DATA_tagged[wp_list[1]][variationType][i])
               
            p_DATA_3 = [[x] for x in (eff_DATA_tagged_L - eff_DATA_not_tagged_M)]
            p_DATA_4 = [[x] for x in (eff_DATA_tagged_M - eff_DATA_not_tagged_T)]

            p_MC = ak.concatenate([p_MC_1, p_MC_2, p_MC_3,p_MC_4], axis=1)
            p_DATA = ak.concatenate([p_DATA_1, p_DATA_2, p_DATA_3, p_DATA_4], axis=1)
                            
            p_MC = ak.prod(p_MC, axis=-1)
            p_DATA = ak.prod(p_DATA, axis=-1)
            btag_sf_fixed_wp = np.divide(p_DATA, p_MC)
            
            # Search for inf or None and set the weight to 1 
            finite_mask = np.isfinite(ak.to_numpy(btag_sf_fixed_wp))
            btag_sf_fixed_wp = ak.where(finite_mask, btag_sf_fixed_wp, 1)
            
            var = re.sub(r'^(up|down)_', '', variation_heavy)
            
            if sample.startswith("TTtoLNu2Q"):
                # need to split events in ttbar parts
                for subsample in subsamples:
                    print(variationType,i,subsample)
                    if variationType == "central":
                        output_by_flavour[subsample][variationType] = btag_sf_fixed_wp*corr_calib.evaluate(f"{sample}__{subsample}","nominal",njets, jetsHt)
                    elif (variationType == "up") & (var!= "central"):
                        output_by_flavour[subsample][variationType] = btag_sf_fixed_wp*corr_calib.evaluate(f"{sample}__{subsample}", f"sf_btag_fixed_multiple_wp_{var}Up",njets, jetsHt)
                    elif (variationType == "down") & (var!= "central") :
                        output_by_flavour[subsample][variationType] = btag_sf_fixed_wp*corr_calib.evaluate(f"{sample}__{subsample}",f"sf_btag_fixed_multiple_wp_{var}Down",njets, jetsHt)

            # Now using the maskes
            #if variationType == "central":
                output = (lf_mask*output_by_flavour["ttLF"][variationType] + 
                          cc_mask*output_by_flavour["ttC"][variationType] + 
                          bb_mask*output_by_flavour["ttB"][variationType])

            #elif (variationType == "up") & (var!= "central"):
            #    output = (lf_mask*output_by_flavour["ttLF"][variationType] + 
            #              cc_mask*output_by_flavour["ttC"][variationType] + 
            #              bb_mask*output_by_flavour["ttB"][variationType])
#
            #elif (variationType == "down") & (var!= "central"):
            #    output = (lf_mask*output_by_flavour["ttLF"][variationType][2] + 
            #              cc_mask*output_by_flavour["ttC"][variationType][2] + 
            #              bb_mask*output_by_flavour["ttB"][variationType][2])

                variationsDict[variationType]["btag_sf"].append(output) 

    if return_variations:
        return (variationsDict["central"]["btag_sf"][0], 
                variation_names, 
                variationsDict["up"]["btag_sf"], 
                variationsDict["down"]["btag_sf"])
    return variationsDict["central"]["btag_sf"][0]


class SF_btag_ttbar_split(WeightWrapper):
    name = "sf_btag_ttbar_split"
    has_variations = True
    
    def __init__(self, params, metadata):
        super().__init__(params, metadata)
        self.params = params
        self.metadata = metadata
        self._variations = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]]["comb"]
        self.jet_coll = params.jet_scale_factors.jet_collection.btag
        
    def compute(self, events, size, shape_variation):
        jetsHt = ak.sum(events[self.jet_coll].pt, axis=1)

        if shape_variation == "nominal":
            nominal, variations, up_var, down_var = ttbar_split_calibration(
                events,
                self.params, 
                events.JetGood, 
                self.metadata["year"], 
                self.metadata["sample"], 
                events[f"n{self.jet_coll}"],
                jetsHt,
                return_variations=True
            )
            return WeightDataMultiVariation(
                name = self.name,
                nominal = nominal,
                variations = variations,
                up = up_var,
                down = down_var
            )
        else:
            return WeightData(
                name = self.name, 
                nominal = ttbar_split_calibration(
                    events,
                    self.params, 
                    events.JetGood, 
                    self.metadata["year"], 
                    self.metadata["sample"], 
                    events[f"n{self.jet_coll}"],
                    jetsHt,
                    return_variations=False
                )
            )