from coffea.util import load
import uproot
import hist
import json

inPath = "/net/data_cms1b/user/nattland/ttHbb/outputs/output_skim_test_v0/"
inputFile = load(inPath+"output_all.coffea")


variables = ["mbb_dRmin"]
categories = ["3j3b_all"]
blinded = True

dc_config = {
    "variations": {},
    "years": [],
    "variables": variables
}

hist_outputs = {}

for var in variables:
    for sample, dataset_dict in inputFile["variables"][var].items():
        for dataset, hist_collection in dataset_dict.items():
            if not categories:
                categories = hist_collection.axes["cat"]
            for category in categories:
                if dataset.startswith("DATA"):
                    if blinded:
                        continue
                    year = "20" + dataset.split("_20")[-1].split("_Era")[0]
                    era = "Era" + dataset.split("_Era")[1]
                    histo = hist_collection[hist.loc(category), :]
                    if len(histo.axes)>2:
                        raise Exception(
                            "Error: Too many axes: {}".format(histo.axes.name)\
                            + "\nCan only convert histograms with max number of axis 2")
                    hist_outputs["{}/{}/{}/{}".format(var, year, category, sample.split("__")[0]+era)] = histo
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
                        if len(histo.axes)>2:
                            raise Exception(
                                "Error: Too many axes: {}".format(histo.axes.name)\
                                + "\nCan only convert histograms with max number of axis 2")
                        if variation == "nominal": variation = ""

                        hist_path = "{}/{}/{}/{}_{}".format(var, year, category, sample, variation)
                        if hist_path in hist_outputs.keys():
                            hist_outputs[hist_path] += histo
                        else:
                            hist_outputs[hist_path] = histo


dc_config["categories"] = categories
dc_config["processes"] = list(dc_config["variations"].keys())
with open(inPath+"datacard_config.json", "w") as outfile:
    dc_config_dump = json.dumps(dc_config, indent=4)
    outfile.write(dc_config_dump)

file = uproot.recreate(inPath+"output_hists.root")
for hist_path, hist_vals in hist_outputs.items():
    file[hist_path] = hist_vals
