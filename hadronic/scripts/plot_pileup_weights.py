import correctionlib
import matplotlib.pyplot as plt
import numpy as np
import mplhep as hep
plt.style.use(hep.style.ROOT)

# Load the correction sets
correction_files = [
    {"name": "BTV", "filename": "params/pileup_weights/puWeights_2024_BTV.json.gz", "key": "Pileup"},
    {"name": "HHbbgg", "filename": "params/puWeights_2024.json.gz", "key": "Collisions2024_preliminary"},
    {"name": "PC", "filename": "params/pileup_weights/puWeights_2024_PC.json.gz", "key": "Collisions2024_378981_386951_GoldenJson"},
]

#corrections = {csets[k] for k in csets}
## Get corrections
#corr_HHbbgg = cset_HHbbgg["Collisions2024_preliminary"]
#corr_BTV = cset_BTV["Pileup"]
#corr_PC = cset_PC["Pileup"]

corrections = {}
for cfile in correction_files:
    cset = correctionlib.CorrectionSet.from_file(cfile["filename"])
    corrections[cfile["name"]] = cset[cfile["key"]]
    print(f"Required input variables for correctionlib evaluation ({cfile['name']}):")
    print(f"Correction name: {corrections[cfile['name']].name}")
    print(f"Input variables: {corrections[cfile['name']].inputs}")

# Example: plot SF for nPU from 0 to 100
sfs = {}
nPU = np.arange(0, 101)
for name, corr in corrections.items():
    sfs[name] = [corr.evaluate(n, "nominal") for n in nPU]

import matplotlib.gridspec as gridspec

fig = plt.figure(figsize=(8, 8))
gs = gridspec.GridSpec(2, 1, height_ratios=[3, 1])

# Top plot: SF comparison
ax0 = plt.subplot(gs[0])
for name, sf_values in sfs.items():
    ax0.plot(nPU, sf_values, label=f"PU SF ({name})")

ax0.set_ylabel("Scale Factor")
ax0.set_title("PU Scale Factor 2024 Comparison")
ax0.legend()
ax0.grid()

# Bottom plot: Ratio
ax1 = plt.subplot(gs[1], sharex=ax0)
reference_sf = np.array(sfs["BTV"])  # Use BTV as reference
for name, sf_values in sfs.items():
    if name != "BTV":  # Skip ratio for reference SF
        ratio = np.array(sf_values) / reference_sf
        ax1.plot(nPU, ratio, label=f"{name}/BTV")
ax1.set_xlabel("nPU")
ax1.set_ylabel("Ratio to BTV")
ax1.legend()
ax1.grid()

plt.tight_layout()
filename = "pu_scale_factor_2024_comparison.png"
print(f"Saving figure to {filename}")
plt.savefig(filename, dpi=300)
