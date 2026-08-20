from pocket_coffea.lib.weights.weights import WeightWrapper, WeightLambda, WeightData, WeightDataMultiVariation
from custom_cut_functions import eq_genTtbarId_100
from collections import defaultdict
import numpy as np
import awkward as ak
import correctionlib
import re
import os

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
        self._variations = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]]["comb"] #+ params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][metadata["year"]]["light"]
        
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

def get_sf_btag_fixed_wp(params, Jets, year, sample, return_variations=True):

    sampleGroups = {
        "ttH" :  [
                "TTH_Hto2B",
                "TTHtoNon2B"
            ],
        "ttbar" : [
                "TTTo2L2Nu",
                "TTToLNu2Q"
            ],
        "top" : [
                "TTLL_ML_to50",
                "TTLL_ML_50",
                "TTNuNu",
                "TTLNu",
                "TTZ",
                "TWminus",
                "TWplus",
            ],
        "Vjets" : [
                "WJetsToLNu",
                "ZZ",
                "WW",
                "WZ",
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
    # Jets = events["JetGood"]

    btag_effi_corr_set = correctionlib.CorrectionSet.from_file(btag_effi_file)
    btag_sf_corr_set = correctionlib.CorrectionSet.from_file(sf_file)

    jetpt = ak.flatten(Jets["pt"])
    jeteta = ak.flatten(Jets["eta"])
    jetflav = ak.flatten(Jets["hadronFlavour"])
    jetcounts = ak.num(Jets["pt"])

    jetpt_heavy = ak.flatten(Jets["pt"][Jets["hadronFlavour"]>3])
    jeteta_heavy = ak.flatten(Jets["eta"][Jets["hadronFlavour"]>3])
    jetflav_heavy = ak.flatten(Jets["hadronFlavour"][Jets["hadronFlavour"]>3])

    jetpt_light = ak.flatten(Jets["pt"][Jets["hadronFlavour"]<4])
    jeteta_light = ak.flatten(Jets["eta"][Jets["hadronFlavour"]<4])
    jetflav_light = ak.flatten(Jets["hadronFlavour"][Jets["hadronFlavour"]<4])

    wp = params.object_preselection["Jet"]["btag"]["wp"]
    print(list(btag_effi_corr_set.keys()))
    print(btag_effi_sample_group + "_wp_" + wp)
    effi_MC = ak.unflatten(
        btag_effi_corr_set[btag_effi_sample_group + "_wp_" + wp].evaluate(jetpt, jeteta, jetflav), 
        counts=jetcounts
    )

    if return_variations:
        paramsBtagVar = params["systematic_variations"]["weight_variations"]["sf_btag_fixed_wp"][year]
        #sf_btag_collection = paramsBtagVar["sf_collection_to_use"]
        #sf_btag_lightFlavorName = paramsBtagVar["light_flavor_name"]
        #if sf_btag_collection not in ["comb", "mujets"]:
        #    print(
        #        "ERROR: type_sf_btag has to be either comb or mujets, "+\
        #        "see documentation here https://btv-wiki.docs.cern.ch"+\
        #        "/PerformanceCalibration/SFUncertaintiesAndCorrelations"+\
        #        "/#working-point-based-sfs-fixedwp-sfs")
        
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

    for variationType, variationColl in variationsDict.items():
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

    # for i in range(10):
    #     print(eventId[i])
    #     for j in range(len(sf_DATA_MC[i])):
    #         print("Jet pt: {:.4f}    Scale Factor: {:.6f}   Btag Efficiency: {:.6f}".format(
    #             Jets["pt"][i][j], 
    #             sf_DATA_MC[i][j], 
    #             effi_MC[i][j]))
    #     print("B-tag event weight: {:.6f}".format(btag_sf_fixed_wp[i]))
    # print(btag_sf_collection)
    # print(variation_names)
    if return_variations:
        return (variationsDict["central"]["btag_sf"][0], 
                variation_names, 
                variationsDict["up"]["btag_sf"], 
                variationsDict["down"]["btag_sf"])
    return variationsDict["central"]["btag_sf"][0]

def get_sf_btag_fixed_multiple_wp(params, Jets, year, sample, return_variations=True):

    sampleGroups = {
        "ttH" :  [
                "TTH_Hto2B",
                "TTHtoNon2B"
            ],
        "ttbar" : [
                "TTTo2L2Nu",
                "TTToLNu2Q"
            ],
        "top" : [
                "TTLL_ML_to50",
                "TTLL_ML_50",
                "TTNuNu",
                "TTLNu",
                "TTZ",
                "TWminus",
                "TWplus",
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

    btag_effi_corr_set = correctionlib.CorrectionSet.from_file(btag_effi_file)
    btag_sf_corr_set = correctionlib.CorrectionSet.from_file(sf_file)

    jetpt = ak.flatten(Jets["pt"])
    jeteta = ak.flatten(Jets["eta"])
    jetflav = ak.flatten(Jets["hadronFlavour"])
    jetcounts = ak.num(Jets["pt"])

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
            
            variationsDict[variationType]["btag_sf"].append(btag_sf_fixed_wp)

    if return_variations:
        return (variationsDict["central"]["btag_sf"][0], 
                variation_names, 
                variationsDict["up"]["btag_sf"], 
                variationsDict["down"]["btag_sf"])
    return variationsDict["central"]["btag_sf"][0]


def sf_btag_fixed_multiple_wp_calibrated(events, params, Jets, year, sample, njets, jetsHt, return_variations=True):

    sampleGroups = {
        "ttH" :  [
                "TTH_Hto2B",
                "TTHtoNon2B"
            ],
        "ttbar" : [
                "TTTo2L2Nu",
                "TTToLNu2Q"
            ],
        "top" : [
                "TTLL_ML_to50",
                "TTLL_ML_50",
                "TTNuNu",
                "TTLNu",
                "TTZ",
                "TWminus",
                "TWplus",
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
            if sample.startswith("TTToLNu2Q"):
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
                "TTToLNu2Q"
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
    
    if sample.startswith("TTToLNu2Q"):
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
            
            if sample.startswith("TTToLNu2Q"):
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