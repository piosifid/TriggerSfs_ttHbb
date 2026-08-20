from coffea.util import load
import hist
import numpy as np
import mplhep as hep
import matplotlib.pyplot as plt
import yaml 


hep.style.use("CMS")




# inputFile1 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withoutJEC_test/output_all.coffea")
# inputFile2 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withJEC_test/output_all.coffea")
# inputFile1 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withoutJEC_test2/output_all.coffea")
# inputFile2 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withJEC_test2/output_all.coffea")
# inputFile1 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withoutJEC_test_new/output_all.coffea")
# inputFile2 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withJEC_test_new/output_all.coffea")
# inputFile1 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withoutJEC_test_22/output_all.coffea")
# inputFile2 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withJEC_test_22/output_all.coffea")
# inputFile1 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withoutJEC_new/output_all.coffea")
# inputFile2 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_TEST_withJEC_new/output_all.coffea")
# inputFile2 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run2/dileptonic/data_mc/output_TEST3/output_all.coffea")
# inputFile = load("/net/data_cms1b/user/nattland/ttHbb/outputs/output_eval_SvsB/output_all.coffea")

inputFile1 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_nT_withoutJEC_23preB/output_all.coffea")
inputFile2 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_nT_withJEC_23preB/output_all.coffea")

# dataSum, MCsum = 0, 0
full_Hists = []
for inputFile in [inputFile1, inputFile2]:
    histos = []
    for key, dic in inputFile["variables"]["jet_1_pt"].items():
        print(key, dic)
        # histo = 
        for era_histo in dic.values():
            # print()
            histos.append(era_histo[hist.loc("baseline_all"), :])
    full_Hists.append(sum(histos))


fig, ax = plt.subplots(1,1,figsize=(10,10))
hep.cms.label("Private Work", data=True,year=2023, ax=ax,com=13.6)
hep.histplot(full_Hists[0], label="JEC from Nano", histtype="step",color="black",ax=ax,yerr=np.sqrt(full_Hists[0].to_numpy()[0]))
hep.histplot(full_Hists[1], label="JEC from PoCo", histtype="step",color="red",ax=ax,yerr=np.sqrt(full_Hists[1].to_numpy()[0]))
ax.legend()
plt.tight_layout(pad=0.1)
plt.savefig("jec_comp_corrlib_v2_DATA_23_pre_NoSkim.png")
# plt.savefig("jec_comp_corrlib_v2_DATA_22postEE.png")
plt.close("all")
    # if key in ["initial", "skim", "presel"]:
    #     print(key)
    #     for key2 in inputFile["cutflow"][key]:
    #         print(key2, inputFile["cutflow"][key][key2], inputFile2["cutflow"][key][key2])
    #         if inputFile["cutflow"][key][key2] != inputFile2["cutflow"][key][key2]: print("##"*50)
    #     # print(inputFile["cutflow"])
    # else:
    #     print(inputFile["cutflow"][key])
    #     for catdic in inputFile["cutflow"][key].keys():
    #         for proc, number in inputFile["cutflow"][key][catdic].items():
    #             print(proc, number, inputFile2["cutflow"][key][catdic][proc])
    #             if number != inputFile2["cutflow"][key][catdic][proc]: print("##"*50)
    # print(dic)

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
