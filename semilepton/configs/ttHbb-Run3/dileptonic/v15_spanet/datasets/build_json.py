import json
from multiprocessing import Pool
import os
import uproot

def process(sample):
    mass = [s for s in sample.split("_") if s.startswith("M-")]
    mass = mass[0][2:]
    files = os.listdir(datadir + "/" + sample)
    files = [datadir + "/" + sample + "/" + file for file in files]
    nEvents = 0
    for f in files:
        data = uproot.open(f)
        nEvents += data["Events"].num_entries

    print(f"{sample}: {len(files)} files, {nEvents} events")

    return {
            f"MC_ttHToBB_M-{mass}_2024": {
                "metadata": {
                    "das_names": "[]",
                    "sample": f"MC_ttHToBB_M-{mass}",
                    "year": "2024",
                    "isMC": "True",
                    "xsec": "1",
                    "nevents": str(nEvents),
                    "size": "1"
                },
                "files": files
            }
    }

# datadir = "/data/dust/user/perezdan/Store/Samples/NANOAODSIM/2018"
# datadir = "/data/dust/user/perezdan/Store/Samples/NANOAODSIM/2024/"
datadir = "/net/data_cms1b/user/nattland/ttHbb/ttH_flatmass_files/2024"

samples = [sample for sample in os.listdir(datadir) if sample.startswith("ttHToBB_TTTo2L2Nu_M")]
samples.sort()

outfile = "datasets_flatmass2.json"
with Pool(16) as pool:
        output = pool.map(process, samples)

outdir = {}
for out in output: outdir.update(out)

with open(outfile, "w") as f:
    json.dump(outdir, f, indent=4)
