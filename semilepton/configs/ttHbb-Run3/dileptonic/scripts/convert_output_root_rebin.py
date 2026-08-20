from coffea.util import load
import uproot
import hist
import json
import numpy as np


def min_counts_rebin_right_to_left(binning, sumw_sum, min_counts=10):
    """ Merges bins from right to left until all processes satisfy the uncertainty condition. """
    new_edges = [binning[-1]]  # Start with the last bin edge
    
    temp_sumw = 0   # Temp storage for each process
    # temp_sumw2 = np.zeros(len(all_sumw2))
    
    # Iterate from right to left
    for i in reversed(range(len(binning) - 1)):
        temp_sumw += sumw_sum[i]  # Sum over all processes
        # Merge bins until **all** processes meet the condition
        if i==0:
            if temp_sumw > min_counts:
                new_edges.append(binning[i])
            else:
                new_edges[-1] = binning[i]
        elif temp_sumw > min_counts or i == 0:
            new_edges.append(binning[i])
            temp_sumw = 0  # Reset accumulator

    # Reverse lists to maintain increasing order
    new_edges.reverse()

    return np.array(new_edges)

def get_min_counts_binning(inputFile, category, variable, min_counts):
    # First, extract histograms and store per-process sumw and sumw2
    all_sumw = []
    binning = None
    for key, dic in inputFile["variables"][variable].items():
        for process, histo in dic.items():
            binning = histo[hist.loc(category), hist.loc("nominal"), :].to_numpy(flow=False)[1]
            sumw = histo[hist.loc(category), hist.loc("nominal"), :].to_numpy(flow=False)[0]
            all_sumw.append(sumw)
    # Compute common binning across all processes
    new_binning = min_counts_rebin_right_to_left(binning, np.sum(all_sumw, axis=0), min_counts)
    print(f"New binning for {category} is:\n{new_binning}")
    return new_binning


def adaptive_rebin_right_to_left(binning, all_sumw, all_sumw2, unc_threshold=0.1):
    """ Merges bins from right to left until all processes satisfy the uncertainty condition. """
    new_edges = [binning[-1]]  # Start with the last bin edge
    
    temp_sumw = np.zeros(len(all_sumw))   # Temp storage for each process
    temp_sumw2 = np.zeros(len(all_sumw2))
    
    # Iterate from right to left
    for i in reversed(range(len(binning) - 1)):
        temp_sumw += [sumw[i] for sumw in all_sumw]  # Sum over all processes
        temp_sumw2 += [sumw2[i] for sumw2 in all_sumw2]

        # Compute per-process relative uncertainty
        rel_unc = np.array([
            np.sqrt(temp_sumw2[p]) / temp_sumw[p] if temp_sumw[p] > 0 else float('inf')
            for p in range(len(all_sumw))
        ])

        # Merge bins until **all** processes meet the condition
        if np.all(rel_unc < unc_threshold) or i == 0:
            new_edges.append(binning[i])
            temp_sumw[:] = 0  # Reset accumulator
            temp_sumw2[:] = 0

    # Reverse lists to maintain increasing order
    new_edges.reverse()

    return np.array(new_edges)

def get_min_MCstat_binning(inputFile, category, variable, unc_threshold):
    # First, extract histograms and store per-process sumw and sumw2
    all_sumw = []
    all_sumw2 = []
    binning = None
    process_names = []

    for key, dic in inputFile["variables"][variable].items():
        for process, histo in dic.items():
            process_names.append(key)
            binning = histo[hist.loc(category), hist.loc("nominal"), :].to_numpy(flow=False)[1]
            sumw = histo[hist.loc(category), hist.loc("nominal"), :].to_numpy(flow=False)[0]
            sumw2 = histo[hist.loc(category), hist.loc("nominal"), :].variances()

            all_sumw.append(sumw)
            all_sumw2.append(sumw2)

    # Compute common binning across all processes
    new_binning = adaptive_rebin_right_to_left(binning, all_sumw, all_sumw2, unc_threshold)
    print(f"New binning for {category} is:\n{new_binning}")
    return new_binning


def rebin_regular_hist(histo, new_binning):
    '''Rebins regular axis of hist.Hist to variable axis, discarding overflow'''
    binning = histo.to_numpy(flow=False)[1]
    sumw = histo.to_numpy(flow=False)[0]
    sumw2 = histo.variances()

    # Rebin histograms using the new common binning
    new_sumw, _ = np.histogram(binning[:-1], bins=new_binning, weights=sumw)
    new_sumw2, _ = np.histogram(binning[:-1], bins=new_binning, weights=sumw2)

    # Create a new hist.Hist histogram
    new_hist = hist.Hist(
        hist.axis.Variable(new_binning, name=histo.axes[0].name, label=histo.axes[0].label),
        storage=hist.storage.Weight()  # Storage to hold sumw and sumw2
    )

    # Fill the histogram with new values
    new_hist[...] = np.stack([new_sumw, new_sumw2], axis=-1)
    return new_hist


def get_dc_outputs(inputFile, vars, unblind):
    dc_config = {
        "variations": {},
        "years": []
    }

    hist_outputs = {}
    for category, variable_dict in vars.items():
        for sample, dataset_dict in inputFile["variables"][variable_dict["variable"]].items():
            for dataset, hist_collection in dataset_dict.items():
                if dataset.startswith("DATA"):
                    if not unblind:
                        continue
                    year = "20" + dataset.split("_20")[-1].split("_Era")[0]
                    # era = "Era" + dataset.split("_Era")[1]
                    hist_path = "{}/data_obs".format(year, category)
                    histo = hist_collection[hist.loc(category), :]
                    if len(histo.axes)>2:
                        raise Exception(
                            "Error: Too many axes: {}".format(histo.axes.name)\
                            + "\nCan only convert histograms with max number of axis 2")
                    if hist_path in hist_outputs.keys():
                        hist_outputs[hist_path] += histo
                    else:
                        hist_outputs[hist_path] = histo
                else:
                    year = "20" + dataset.split("_20")[-1]
                    if year not in dc_config["years"]: dc_config["years"].append(year)
                    if sample not in dc_config["variations"].keys(): 
                        varList = []
                        for vari in list(hist_collection.axes["variation"]):
                            if vari.endswith("Up"): varList.append(vari[:-2])
                        dc_config["variations"][sample] = varList
                    for variation in hist_collection.axes["variation"]:
                        histo = hist_collection[hist.loc(category), hist.loc(variation), :]
                        histo = rebin_regular_hist(histo, variable_dict["binning"])
                        if len(histo.axes)>2:
                            raise Exception(
                                "Error: Too many axes: {}".format(histo.axes.name)\
                                + "\nCan only convert histograms with max number of axis 2")
                        if variation == "nominal": variation = ""
                        else: variation = "_"+variation

                        hist_path = "{}/{}{}".format(category, sample, variation)

                        if hist_path in hist_outputs.keys():
                            hist_outputs[hist_path] += histo
                        else:
                            hist_outputs[hist_path] = histo

    if not unblind:
        # for year in dc_config["years"]:
        for cat in vars.keys():
            # yearCat = year + "_" + cat
            hist_path = "{}/data_obs".format(cat)
            for hKey in hist_outputs.keys(): 
                if hKey.startswith(cat):
                    hAxis = hist_outputs[hKey].axes
                    hist_outputs[hist_path] = hist.Hist(*hAxis)
                    break
    # print(hist_outputs.keys())
    dc_config["categories"] = list(vars.keys())
    dc_config["processes"] = list(dc_config["variations"].keys())
    # raise Exception("Test")
    return dc_config, hist_outputs


if __name__=="__main__":
    # inPath = "/net/data_cms1b/user/nattland/ttHbb/outputs/output_spanet_2022postEE_LMT/"
    # inPath = "/net/data_cms1b/user/nattland/ttHbb/outputs/output_spanet_2022postEE_LMT_fineBins/"
    inPath = "/net/data_cms1b/user/nattland/ttHbb/outputs/output_spanet_eval_22_23_full/"
    outPath = inPath
    inputFile = load(inPath+"output_all.coffea")

    file_postfix = "minCount10_init50_22_23"
    unblind = False

    unc_threshold = 0.1  # Relative uncertainty threshold
    min_counts = 10

    vars = {
        "CR_ttLF": {
            "variable": "spascore_ttLF",
            "binning": [0., 0.205, 0.279, 0.328, 0.369, 0.408, 0.443, 0.477, 0.511, 0.547, 1.],
        },
        "CR_ttC": {
            "variable": "spascore_ttC",
            "binning": [0., 0.151, 0.207, 0.242, 0.27,  0.297, 0.325, 0.353, 0.384, 0.424, 1.],
        },
        "CR_ttb": {
            "variable": "spascore_ttb",
            "binning": [0., 0.147, 0.159, 0.17, 0.181, 0.197, 0.215, 0.243, 0.291, 0.389, 1.],
        },
        "CR_tt2b": {
            "variable": "spascore_tt2b",
            "binning": [0., 0.024, 0.035, 0.048, 0.063, 0.082, 0.113, 0.154, 0.225, 0.39, 1.],
        },
        "CR_ttbb": {
            "variable": "spascore_ttbb",
            "binning": [0., 0.027, 0.036, 0.045, 0.056, 0.071, 0.088, 0.113, 0.157, 0.272, 1.],
        },
        "SR": {
            "variable": "spascore_TTH_Hto2B",
            "binning": [0., 0.093, 0.148, 0.22,  0.311, 0.416, 0.523, 0.63,  0.734, 0.848, 1.],
        },
    }



    for category, bin_dict in vars.items():
        bin_dict["binning"] = get_min_counts_binning(inputFile, category, bin_dict["variable"], min_counts)
        # raise Exception("TEST")
        # bin_dict["binning"] = get_min_MCstat_binning(inputFile, category, bin_dict["variable"], unc_threshold)

    dc_config, hist_outputs = get_dc_outputs(inputFile, vars, unblind)

    with open(outPath+"datacard_config_"+file_postfix+".json", "w") as outfile:
        dc_config_dump = json.dumps(dc_config, indent=4)
        outfile.write(dc_config_dump)

    file = uproot.recreate(outPath+"output_shapes_"+file_postfix+".root")
    for hist_path, hist_vals in hist_outputs.items():
        # print(hist_path)
        file[hist_path] = hist_vals