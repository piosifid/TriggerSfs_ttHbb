import CombineHarvester.CombineTools.ch as ch
import json

outpath = "/nfs/dust/cms/user/phnattla/ttHbb_Run3/Outputs/Output_money_Kai_SL/"

with open(outpath+"datacard_config.json") as json_file:
    dc_config = json.load(json_file)

sig_procs = ["MC_ttH"]
bkg_procs = dc_config["processes"]
for proc in sig_procs: bkg_procs.remove(proc)


yearCats = []
for year in dc_config["years"]:
    for cat in dc_config["categories"]:
        yearCats.append("{}_{}".format(year, cat))

categories = list(enumerate(yearCats))
cb = ch.CombineHarvester()
print(categories)

cb.AddObservations({"*"}, {"ttHbb"}, {"13p6TeV"}, {"SL"}, categories)
cb.AddProcesses({"*"}, {"ttHbb"}, {"13p6TeV"}, {"SL"}, sig_procs, categories, True)
cb.AddProcesses({"*"}, {"ttHbb"}, {"13p6TeV"}, {"SL"}, bkg_procs, categories, False)
for proc, variations in dc_config["variations"].items():
    for variation in variations:
        cb.cp().process([proc]).AddSyst(
            cb, variation, "shape", ch.SystMap()(1.00)
        )

cb.cp().ExtractShapes(
    outpath+"output_shapes.root",
    "$BIN/$PROCESS",
    "$BIN/$PROCESS_$SYSTEMATIC"
)
# bbb = ch.BinByBinFactory()
# bbb.SetAddThreshold(0.1).SetFixNorm(True)
# bbb.AddBinByBin(cb.cp().backgrounds(), cb)
ch.SetStandardBinNames(cb)

# for year in dc_config["years"]:
    # for cat in dc_config["categories"]:
        # cb.WriteDatacard("datacard_{}_{}.txt".format(year, cat), "output_shapes_test.root")
cb.WriteDatacard("datacard_test_v2.txt", "output_shapes_test_v2.root")