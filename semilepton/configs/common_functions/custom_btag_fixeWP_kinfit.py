from pocket_coffea.lib.weights.weights import WeightWrapper, WeightLambda, WeightData, WeightDataMultiVariation
import numpy as np
import awkward as ak
import correctionlib

class SF_btag_fixed_wp_kinfit(WeightWrapper):
    name = "sf_btag_fixed_wp_kinfit"
    has_variations = True
    
    def __init__(self, params, metadata):
        super().__init__(params, metadata)
        self.params = params
        self.metadata = metadata
        self._variations = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]]["btag_variations"]
        
    def compute(self, events, size, shape_variation):
        
        if shape_variation == "nominal":
            nominal, variations, up_var, down_var = get_sf_btag_fixed_wp_kinfit(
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
                nominal = get_sf_btag_fixed_wp_kinfit(
                    self.params, 
                    events.JetGood, 
                    self.metadata["year"], 
                    self.metadata["sample"], 
                    return_variations=False
                )
            )


def get_sf_btag_fixed_wp_kinfit(params, Jets, year, sample, return_variations=True):
    paramsBtagSf = params["jet_scale_factors"]["btagSF"][year]
    btag_algo = params["btagging"]["working_point"][year]["btagging_algorithm"]
    btag_wps = params["btagging"]["working_point"][year]["btagging_WP"]
    
    btag_effi_sample_group = ""
    for sampleGroupName, sampleGroup in paramsBtagSf["sampleGroups"].items():
        if sample in sampleGroup:
            btag_effi_sample_group = sampleGroupName
    if btag_effi_sample_group == "":
        raise Exception("WARNING: Sample does not correspond to one of the given sample groupings!")

    btag_effi_corr_set = correctionlib.CorrectionSet.from_file(paramsBtagSf["btagEfficiencyFile"][btag_algo])
    btag_sf_corr_set = correctionlib.CorrectionSet.from_file(paramsBtagSf["file"])
    # PRELIMINARY
    # CORRECTION ONLY APPLIED TO b JETS, NO c AND udsg!!!!!!!!!!!
    Jets = Jets[Jets["hadronFlavour"]>4]
    jetpt = ak.flatten(Jets["pt"])
    jeteta = ak.flatten(Jets["eta"])
    jetflav = ak.flatten(Jets["hadronFlavour"])
    jetcounts = ak.num(Jets["pt"])

    jetpt_heavy = ak.flatten(Jets["pt"][Jets["hadronFlavour"]>3])
    jeteta_heavy = ak.flatten(Jets["eta"][Jets["hadronFlavour"]>3])
    jetflav_heavy = ak.flatten(Jets["hadronFlavour"][Jets["hadronFlavour"]>3])


    wp = params.object_preselection["Jet"]["btag"]["wp"]
    effi_MC = ak.unflatten(
        btag_effi_corr_set[btag_effi_sample_group + "_wp_" + wp + "_nominal"].evaluate(jetpt, jeteta, jetflav), 
        counts=jetcounts
    )

    paramsBtagVar = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][year]
    sf_btag_collection = paramsBtagVar["sf_collection_to_use"]
    if sf_btag_collection not in ["kinfit"]:
        raise Exception(
            "ERROR: type_sf_btag has to be kinfit, for this implementation. Otherwise use different CustomWeights object")
    
    btag_sf_name = paramsBtagSf["fixed_wp_name_map"][btag_algo]


    heavy_variations = paramsBtagVar[sf_btag_collection]

    if return_variations:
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

        
        variationsDict = {
            "central": {
                "light": ["central"],
                "heavy": ["central"],
                "btag_sf": []
            },
            "up": {
                "heavy": heavyVarUp,
                "btag_sf": []
            },
            "down": {
                "heavy": heavyVarDown,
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

    for variationType, variationColl in variationsDict.items():
        for variation_heavy in variationColl["heavy"]:
            sf_heavy_flat = btag_sf_corr_set[btag_sf_name+"_"+sf_btag_collection].evaluate(
                variation_heavy, 
                wp, 
                jetflav_heavy, 
                abs(jeteta_heavy), 
                jetpt_heavy
            )
            sf_flat = ak.to_numpy(ak.copy(jetpt))
            sf_flat[jetflav>3] = sf_heavy_flat
            sf_flat[jetflav<4] = 1
            sf_DATA_MC = ak.unflatten(sf_flat, jetcounts)
            

            effi_DATA = ak.prod([sf_DATA_MC, effi_MC], axis=0)

            Jets = ak.with_field(Jets, effi_MC, "effi_MC_"+wp)
            Jets = ak.with_field(Jets, effi_DATA, "effi_DATA_"+wp)

            Jets_not_tagged = Jets[Jets[btag_algo] <= btag_wps[wp]]
            Jets_tagged = Jets[Jets[btag_algo] > btag_wps[wp]]

            p_MC_1 = 1 - Jets_not_tagged["effi_MC_"+wp]
            p_MC_2 = Jets_tagged["effi_MC_"+wp]

            p_DATA_1 = 1 - Jets_not_tagged["effi_DATA_"+wp]
            p_DATA_2 = Jets_tagged["effi_DATA_"+wp]

            p_MC = ak.concatenate([p_MC_1, p_MC_2], axis=1)
            p_MC = ak.prod(p_MC, axis=-1)
            p_DATA = ak.concatenate([p_DATA_1, p_DATA_2], axis=1)
            p_DATA = ak.prod(p_DATA, axis=-1)

            btag_sf_fixed_wp = np.divide(p_DATA, p_MC)

            variationsDict[variationType]["btag_sf"].append(btag_sf_fixed_wp)
    
    if return_variations:
        return (variationsDict["central"]["btag_sf"][0], 
                variation_names, 
                variationsDict["up"]["btag_sf"], 
                variationsDict["down"]["btag_sf"])
    return variationsDict["central"]["btag_sf"][0]
