from coffea.util import load
import hist
import numpy as np
import mplhep as hep
import matplotlib.pyplot as plt
import yaml 

inputFile1 = load("/home/home4/institut_1b/nattland/ttHbb_analysis/tth-configs-desy-ac/configs/ttHbb-Run3/dileptonic/DL_baseline/output_Data_MC/output_all.coffea")
print(inputFile1.keys())
print(inputFile1["sumw"])