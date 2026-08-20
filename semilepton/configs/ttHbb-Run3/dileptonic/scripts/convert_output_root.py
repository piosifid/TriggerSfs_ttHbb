from coffea.util import load
import uproot
import hist
import json
import click

@click.command()
@click.option('-i', '--inpath', type=str, help='Input path to folder with output_all.coffea file', required=True)
@click.option('--filename', type=str, help='Name of coffea output file. Default  is output_all.coffea', required=False, default="output_all.coffea")
@click.option('-o', '--outpath', type=str, help='Output path. Default is the input path', required=False)
@click.option('-v', '--var', type=str, help='Variables to export to root', required=False)
@click.option('-c', '--categories', type=str, multiple=True, help='Categories to export to root', required=False)
@click.option('--unblind', is_flag=True, help='Also export data to root file', required=False, default=False)

def produce_datacard(inpath, filename, outpath, var, categories, unblind):
    input_file = load(inpath+filename)
    if not outpath:
        outpath = inpath

    dc_config = {
        "variations": {},
        "years": [],
        "variable": var
    }

    hist_outputs = {}
    data_outputs = {}

    if not var:
        var = list(input_file["variables"].keys())[0]
        print("No variable given as input. Using {} as variable.".format(var))

    
    for sample, dataset_dict in input_file["variables"][var].items():
        for dataset, hist_collection in dataset_dict.items():
            if not categories:
                categories = hist_collection.axes["cat"]
                print("No categories given as input. Using all categories: ", categories)
            for category in categories:
                if dataset.startswith("DATA"):
                    if not unblind:
                        continue
                    year = "20" + dataset.split("_20")[-1].split("_Era")[0]
                    hist_path = "{}_{}/data_obs".format(year, category)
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
                        if len(histo.axes)>2:
                            raise Exception(
                                "Error: Too many axes: {}".format(histo.axes.name)\
                                + "\nCan only convert histograms with max number of axis 2")
                        if variation == "nominal": variation = ""
                        else:
                            variation = "_"+variation

                        hist_path = "{}_{}/{}{}".format(year, category, sample, variation)
                        if hist_path in hist_outputs.keys():
                            hist_outputs[hist_path] += histo
                        else:
                            hist_outputs[hist_path] = histo


    if not unblind:
        for year in dc_config["years"]:
            for cat in categories:
                yearCat = year + "_" + cat
                hist_path = "{}_{}/data_obs".format(year, cat)
                for hKey in hist_outputs.keys(): 
                    if hKey.startswith(yearCat):
                        hAxis = hist_outputs[hKey].axes
                        hist_outputs[yearCat+"/data_obs"] = hist.Hist(*hAxis)
                        break


    dc_config["categories"] = categories
    dc_config["processes"] = list(dc_config["variations"].keys())
    with open(outpath+"datacard_config.json", "w") as outfile:
        dc_config_dump = json.dumps(dc_config, indent=4)
        outfile.write(dc_config_dump)

    file = uproot.recreate(outpath+"output_shapes.root")
    for hist_path, hist_vals in hist_outputs.items():
        file[hist_path] = hist_vals



if __name__ == "__main__":
    produce_datacard()
