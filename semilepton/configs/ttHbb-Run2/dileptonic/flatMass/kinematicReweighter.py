from coffea.util import load
import hist
import numpy as np
import awkward as ak




inputFile = load("/net/data_cms1b/user/nattland/ttHbb/outputs/output_spanet_flatMass_2018/output_all.coffea")

# dataSum, MCsum = 0, 0
for samp, samp_dic in inputFile["columns"].items():
    # print(samp)
    for samp_year, cat_dic in samp_dic.items():
        columns = cat_dic["baseline_all"]
        idcs = {}
        print(sum(columns["SPANetIdc_Idx_t_b"].value==-1))
        print(sum(columns["SPANetIdc_Idx_at_b"].value==-1))
        for idc, val in columns.items():
            if idc.startswith("SPANetIdc"):
                maski = ak.mask(val.value, val.value != -1)
                print(idc,)
                print(maski)
                idcs[idc] = maski
        # print(key)
        # print(dic["baseline_all"].keys())

        # print(["SPANetIdc_Idx_t_b"].value)
        # idx_t = ak.mask()
        # break
    break
    # for histo in dic.values():
        # print(histo.axes)
        # hist_nom = histo[hist.loc("baseline_all"), hist.loc("nominal"), :]
        # print(hist_nom)
        # sumw = histo[hist.loc("SR"), hist.loc("nominal"), :].to_numpy(flow=False)[0]
        # sumw2 = histo[hist.loc("SR"), hist.loc("nominal"), :].variances()
        # relErr = np.sqrt(sumw2)/sumw
        # print("binning: ", binning)
        # print("sumw", sumw)
        # print("sumw2", sumw2)
        # print("sqrt(sumw2)/sumw", relErr)
