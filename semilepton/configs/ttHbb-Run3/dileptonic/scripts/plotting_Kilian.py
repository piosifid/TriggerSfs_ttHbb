import awkward as ak
from coffea.util import load
import matplotlib.pyplot as plt
import numpy as np
import mplhep as hep
import os
import argparse
from pocket_coffea.utils.plot_utils import Shape
import sys


var_argNames = {
	"nJets" : "nJets",
	"deltaR" : "deltaRbb_min",
	"nBJets" : "nBJets",
	"nLeptons" : "nLeptons",
	"Lpt1" : "LeptonGood_pt_1",
	"Lpt2" : "LeptonGood_pt_2",
	"Leta1" : "LeptonGood_eta_1",
	"Leta2" : "LeptonGood_eta_2",
	"Lphi1" : "LeptonGood_phi_1",
	"Lphi2" : "LeptonGood_phi_2",
	"bjet_pt_1" : "bjet_pt_1",
	"bjet_pt_2" : "bjet_pt_2",
	"bjet_pt_3" : "bjet_pt_3",
	"bjet_pt_4" : "bjet_pt_4",
	"bjet_eta_1": "bjet_eta_1",
	"bjet_eta_2": "bjet_eta_2",
	"bjet_eta_3": "bjet_eta_3",
	"bjet_eta_4": "bjet_eta_4",
	"bjet_phi_1": 'bjet_phi_1',
	"bjet_phi_2": 'bjet_phi_2',
	"bjet_phi_3": 'bjet_phi_3',
	"bjet_phi_4": 'bjet_phi_4',
	"met_pt" : "MET_pt",
}



parser = argparse.ArgumentParser()
parser.add_argument("--var", "-v", default="all", help=f"variable to be plotted \n options: {var_argNames.keys()} \n default: \"all\"" )
parser.add_argument("--logscale", "-log", action='store_true', help="apply logscale, default: False" )
parser.add_argument("--Output", "-o", default=False, help="choose directory with output file" )
parser.add_argument("--NoUnc", "-unc", default="all",help="select which uncertainties to exclude in plot")
args = parser.parse_args()
var_args = [args.var]
log = args.logscale
print(log)
Output = args.Output
NoUnc = args.NoUnc

if NoUnc != "all" and NoUnc != "none" and NoUnc != "sys" and NoUnc != "theo" and NoUnc != "stat":
	print("invalid uncertainty to exclude")
	sys.exit()

print("creating plots for", var_args[0], "with logscale", str(log))

#read categories
filename = Output + "/output_all.coffea"
inputFile = load(filename)
categories = [
]

# ~ print(dir(inputFile['variables']["nJets"]))

for step in inputFile['sumw'].keys():
	categories.append(step)
categories.sort()
print("cats",categories)

#create folders
if os.path.isdir(Output):
	try:
		os.makedirs(Output + "/my_plots")
	except FileExistsError:
		pass

	try:
		for cat in categories:
			os.makedirs(Output + "/my_plots/"+cat)
	except FileExistsError:
		pass

def sum_over_hists(file):
	var = load(file)["variables"]
	outdict = {}
	for H in var.keys():
		concdict = {}
		samples = var[H]
		outdict.update({f"{str(H)}": 0})
		for s in samples.keys():
			datasets = samples[s]
			concdict.update({f"{str(s)}": 0})
			for d in datasets.keys():
				hist_obj = datasets[d]
				#print(hist_obj)
				if concdict[str(s)] == 0:
					concdict.update({f"{str(s)}": hist_obj})
				else:
					concdict[str(s)] += hist_obj
			outdict.update({f"{str(H)}": concdict})
	return outdict
	
output = sum_over_hists(filename)
print(output.keys())

for key in output.keys():
	var_argNames.update({key : key})

varBetterNames = {
	"nJets": r"$N_{JetGood}$",
	"deltaRbb_min": r"min($\Delta R(bb)$)",
	"nBJets": r"$N_{BJetGood}$",
	"nLeptons" : r"$N_{LeptonsGood}$",
	'LeptonGood_eta_1' : r"$\eta^{l_L}$",
	'LeptonGood_pt_1' : r"$P_T^{l_L}~[GeV]$",
	'LeptonGood_phi_1': r"$\Phi^{l_L}$" ,
	'LeptonGood_pdgId_1' : 'LeptonGood_pdgId_1',
	'LeptonGood_eta_2' : r"$\eta^{l_T}$",
	'LeptonGood_pt_2'  : r"$P_T^{l_T}~[GeV]$",
	'LeptonGood_phi_2' : r"$\Phi^{l_T}$",
	'LeptonGood_pdgId_2' : 'LeptonGood_pdgId_2',
	"bjet_pt_1" : r"$p_T^{b_1}$",
	"bjet_pt_2" : r"$p_T^{b_2}$",
	"bjet_pt_3" : r"$p_T^{b_3}$",
	"bjet_pt_4" : r"$p_T^{b_4}$",
	"bjet_eta_1" : r"$\eta^{b_1}$",
	"bjet_eta_2" : r"$\eta^{b_2}$",
	"bjet_eta_3" : r"$\eta^{b_3}$",
	"bjet_eta_4" : r"$\eta^{b_4}$",
	"bjet_phi_1" : r"$\Phi^{b_1}$",
	"bjet_phi_2" : r"$\Phi^{b_2}$",
	"bjet_phi_3" : r"$\Phi^{b_3}$",
	"bjet_phi_4" : r"$\Phi^{b_4}$",
	"MET_pt" : r"$m_{ll}$",
	"mbb_dRmin": r"$m_{bb}(\text{closest in }$\Delta R)$"
	}
	
betterNames = {}
for key in output.keys():
		if "LeptonGood" in key:
			if "pt_1" in key:
				betterNames.update({key : varBetterNames["LeptonGood_pt_1"]})
			elif "pt_2" in key:
				betterNames.update({key : varBetterNames["LeptonGood_pt_2"]})
			elif "eta_1" in key:
				betterNames.update({key : varBetterNames["LeptonGood_eta_1"]})
			elif "eta_2" in key:
				betterNames.update({key : varBetterNames["LeptonGood_eta_2"]})
			elif "phi_1" in key:
				betterNames.update({key : varBetterNames["LeptonGood_eta_1"]})
			elif "phi_2" in key:
				betterNames.update({key : varBetterNames["LeptonGood_eta_2"]})
		elif "bjet" in key:
			if "pt_1" in key:
				betterNames.update({key : varBetterNames["bjet_pt_1"]})
			elif "pt_2" in key:
				betterNames.update({key : varBetterNames["bjet_pt_2"]})
			elif "pt_3" in key:
				betterNames.update({key : varBetterNames["bjet_pt_3"]})
			elif "pt_4" in key:
				betterNames.update({key : varBetterNames["bjet_pt_4"]})
			elif "eta_1" in key:
				betterNames.update({key : varBetterNames["bjet_eta_1"]})
			elif "eta_2" in key:
				betterNames.update({key : varBetterNames["bjet_eta_2"]})
			elif "eta_3" in key:
				betterNames.update({key : varBetterNames["bjet_eta_3"]})
			elif "eta_4" in key:
				betterNames.update({key : varBetterNames["bjet_eta_4"]})
			elif "phi_1" in key:
				betterNames.update({key : varBetterNames["bjet_eta_1"]})
			elif "phi_2" in key:
				betterNames.update({key : varBetterNames["bjet_eta_2"]})
			elif "phi_3" in key:
				betterNames.update({key : varBetterNames["bjet_eta_3"]})
			elif "phi_4" in key:
				betterNames.update({key : varBetterNames["bjet_eta_4"]})
		elif "nJets" in key:
			betterNames.update({key : varBetterNames["nJets"]})
		elif "nBJets" in key:
			betterNames.update({key : varBetterNames["nBJets"]})
		elif "MET_pt" in key:
			betterNames.update({key : varBetterNames["MET_pt"]})
		elif "deltaRbb_min" in key:
			betterNames.update({key : varBetterNames["deltaRbb_min"]})
		elif "mbb_dRmin" in key:
			betterNames.update({key : varBetterNames["mbb_dRmin"]})
		elif "nLeptons" in key:
			betterNames.update({key : varBetterNames["nLeptons"]})

#plot for single variable and all categories
def plotter(var,output,log,cats=categories):
	mcSamps = {
		"ttH": {"fancyName": r"$t\overline{t}H$",
				"color": "blue",
				"sampName": ["TTH_Hto2B"], 
				"hists": {},
				"var": {}},
		# "VV":  {"fancyName": r"$VV$",
		# 		"color": "darkgreen",
		# 		"sampName": ["WWto2L2Nu","WZto3LNu"], 
				# "sampName": ["WWto2L2Nu","ZZto2L2Nu","WZto3LNu"], 
				# "hists": {},
				# "var": {}},
		"ttV": {"fancyName": r"$t\overline{t}V$",
				"color": "blue",
				"sampName": ["TTZ-ZtoQQ","TTNuNu","TTLNu","TTLL"], 
				"hists": {},
				"var": {}},
		"ttB": {"fancyName": r"$t\overline{t}B$",
				"color": "maroon",
				"sampName": ["TTTo2L2Nu__ttB","TTToLNu2Q__ttB"], 
				"hists": {},
				"var": {}},
		"ttC": {"fancyName": r"$t\overline{t}C$",
				"color": "firebrick",
				"sampName": ["TTTo2L2Nu__ttC","TTToLNu2Q__ttC"], 
				"hists": {},
				"var": {}},
		"ttLF": {"fancyName": r"$t\overline{t}LF$",
				"color": "salmon",
				"sampName": ["TTTo2L2Nu__ttLF","TTToLNu2Q__ttLF"], 
				"hists": {},
				"var": {}},
		"t":  {"fancyName": r"$Single Top$",
				"color": "blueviolet",
				"sampName": ["TWto2L2Nu"], 
				"hists": {},
				"var": {}},
		# "DY": {"fancyName": r"DY",
		# 		"color": "yellow",
		# 		"sampName": ["DYJetsToLL"], 
		# 		"hists": {},
		# 		"var": {}},
	}
	
	#cross section uncertainties for different processes
	mcTheo = {
		# ~ "TTH" : {"err" : 8, "sampName" : ["TTH_Hto2B"]},
		# "WW" : {"err" : 4, "sampName" : ["WWto2L2Nu"]},
		# "WZ" : {"err" : 6, "sampName" : ["WZto3LNu"]},
		# "ZZ" : {"err" : 5.6, "sampName" : ["ZZto2L2Nu"]},
		"TTZ" : {"err" : 8.9, "sampName" : ["TTZ-ZtoQQ","TTNuNu","TTLL"]},
		"TTW" : {"err" : 13.5, "sampName" : ["TTLNu"]},
		"TT" : {"err" : 4.8, "sampName" : ["TTTo2L2Nu__ttB","TTToLNu2Q__ttB",
											"TTTo2L2Nu__ttC","TTToLNu2Q__ttC",
											"TTTo2L2Nu__ttLF","TTToLNu2Q__ttLF"]},
		"T" : {"err" : 3.1, "sampName" : ["TWto2L2Nu"]},
		# "DY" : {"err" : 2, "sampName" : ["DYJetsToLL"]},
	}
	
	data_keys = [
		"TTH_Hto2B", 
		"TTZ-ZtoQQ",
		"TTNuNu",
		"TTLNu",
		"TTLL", 
		"TTTo2L2Nu__ttB",
		"TTToLNu2Q__ttB", 
		"TTTo2L2Nu__ttC",
		"TTToLNu2Q__ttC", 
		"TTTo2L2Nu__ttLF",
		"TTToLNu2Q__ttLF", 
		"TWto2L2Nu"
		# 'DATA_MuonEG__rmOverlap',
		# 'DATA_DoubleMuon__rmOverlap',
		# 'DATA_EGamma__rmOverlap'
	]
	
	data = 0
	dataHist = 0
	# ~ print(output.keys())
	data = output[var]
	for key in data_keys:
		dataHist += data[key]
	dataArr = dataHist.to_numpy(flow=True)
	for entry in dataArr[0]:
		entry[1]+=entry[0]
		entry[-2]+=entry[-1]
	dataCounts = {}
	# print(dataArr)
	for i in range(len(categories)):
		# print(dataArr[0][i])
		dataCounts.update({categories[i] : dataArr[0][0][i][1:-1]})
	dataBins = dataArr[-1][1:-1]
	# ~ print(dataArr)
	
	
	#join MC Sets
	keyOrder = ["ttV","t","ttLF","ttC","ttB"]
	allSampsOrder = ["ttV","t","ttLF","ttC","ttB","ttH"]
	MClabels = [mcSamps[key]["fancyName"] for key in keyOrder]
	
	# ~ MC Hists to Numpy
	for key in keyOrder:
		MC_Hist = 0
		for samps in mcSamps[key]["sampName"]:
			MC_Hist += data[samps]
		MCArr = MC_Hist.to_numpy(flow=True)
		for entry in MCArr[0]:
			entry[0][1]+=entry[0][0]
			entry[0][-2]+=entry[0][-1]
		# ~ mcSamps[key].update({"hists" : {
			# ~ })
		for i in range(len(categories)):
			mcSamps[key]["hists"].update({categories[i] : MCArr[0][i][0][1:-1]})
	
	mccolors = [mcSamps[key]["color"] for key in keyOrder]
	
	
	ttH_data = data["TTH_Hto2B"].to_numpy(flow=True)
	for entry in ttH_data[0]:
		entry[0][1]+=entry[0][0]
		entry[0][-2]+=entry[0][-1]
	for i in range(len(categories)):
		mcSamps["ttH"]["hists"].update({categories[i] : ttH_data[0][i][0][1:-1]})
	
	shifts = ['pileupDown', 'pileupUp', 'sf_ele_idDown', 'sf_ele_idUp', 'sf_ele_recoDown', 'sf_ele_recoUp']
	
	# ~ mcStat
	for key in allSampsOrder:
		MC_Hist = 0
		for samps in mcSamps[key]["sampName"]:
			MC_Hist += data[samps]
			# ~ print("stat",samps, data[samps].to_numpy(flow=True)[0][1][0])
		MCvar = MC_Hist.variances(flow=True)
		
		for i in range(len(categories)):
			MCvar[i][0][1] += MCvar[i][0][0]
			MCvar[i][0][-2] += MCvar[i][0][-1]
			# ~ print("sus", MCvar[1][0][1:-1])
		for i in range(len(categories)):
			mcSamps[key]["var"].update({categories[i] : {"up" : MCvar[i][0][1:-1], "down" : MCvar[i][0][1:-1]}})


	hep.style.use("CMS")
	for key in cats:
		sys_var = []
		Up = []
		Down = []
		
		#MCsys
		for samp in keyOrder:
			j=categories.index(key)
			# ~ print(samp,"cat",j)

			for samps in mcSamps[samp]["sampName"]:
				Hist= data[samps]
				nom = Hist.to_numpy(flow=True)[0][j][0]
				# ~ print("sys",samps, nom)
				for i in range(1,len(shifts),2):
					Up.append(Hist.to_numpy(flow=True)[0][j][i+1]-nom)
					Down.append(Hist.to_numpy(flow=True)[0][j][i]-nom)
		all_up = []
		all_down = []
		for i in range(len(Up)):
			all_up.append(np.where(Up[i]>0,Up[i],0))
			all_up.append(np.where(Down[i]>0,Down[i],0))
			all_down.append(np.where(Up[i]<0,Up[i],0))
			all_down.append(np.where(Down[i]<0,Down[i],0))
		sys_var_up = np.zeros(len(dataBins)+1)
		sys_var_down = np.zeros(len(dataBins)+1)
		for i in all_up:
			sys_var_up += i**2
		for i in all_down:
			sys_var_down += i**2

		sys_var_up[-2] += sys_var_up[-1]
		sys_var_up[1] += sys_var_up[0]
		sys_var_down[-2] += sys_var_down[-1]
		sys_var_down[1] += sys_var_down[0]
		sys_var_up = sys_var_up[1:-1]
		sys_var_down = sys_var_down[1:-1]
		sys_unc_up = np.sqrt(sys_var_up)
		sys_unc_down = np.sqrt(sys_var_down)
		# ~ print("sysunc")
		# ~ print(sys_unc_up)
		# ~ print(sys_unc_down)
		
		#MCtheo
		theoVars = []
		for proc in mcTheo.keys():
			j=categories.index(key)
			# ~ print(proc,"cat",j)

			
			Hist = 0
			for samp in mcTheo[proc]["sampName"]:
				Hist += data[samp]
				sus = data[samp]
				# ~ print("theo",samp,sus.to_numpy(flow=True)[0][j][0])
				# ~ print("theo",samp,Hist.to_numpy(flow=True)[0][j][0])
			nom = Hist.to_numpy(flow=True)[0][j][0]
			# ~ print("theo",proc,nom)
			theovar = (nom*mcTheo[proc]["err"]/100)**2
			theovar[1] += theovar[0]
			theovar[-2] += theovar[-1]
			theovar = theovar[1:-1]
			theoVars.append(theovar)
		# ~ print(theoVars)
		var_theo = sum(theoVars)
		# ~ print(var_theo)
		# ~ print(sys_var_up)
		
		#MCstat
		var_up = np.zeros(len(dataBins)-1)
		var_down = np.zeros(len(dataBins)-1)
		for samp in keyOrder:
			var_up += mcSamps[samp]["var"][key]["up"]
			var_down += mcSamps[samp]["var"][key]["down"]
		
		# ~ print(var_up)
		#sys+theo
		sysTheo_unc_up = np.sqrt(sys_var_up+var_theo)
		sysTheo_unc_down = np.sqrt(sys_var_down+var_theo)
		
		#full MCerr
		unc_up = np.sqrt(var_up+sys_var_up+var_theo)
		unc_down = np.sqrt(var_down+sys_var_down+var_theo)
		
		fig, ax = plt.subplots(2,1,height_ratios=[3,1], figsize=(10,10),sharex=True)
		hep.cms.label("Private Work", data=True, lumi=26.67,year=2022, ax=ax[0],com=13.6)
		nJet_sim_arr = []
		for samp in keyOrder:
			nJet_sim_arr.append((mcSamps[samp]["hists"][key], dataBins))
		hep.histplot((dataCounts[key],dataBins), label="Data", histtype="errorbar",color="black",ax=ax[0],yerr=np.sqrt(dataCounts[key]))
		hep.histplot(nJet_sim_arr, stack=True, histtype="fill", label=MClabels, color=mccolors, ax=ax[0])
		hep.histplot((mcSamps["ttH"]["hists"][key],dataBins), histtype="step", label=r"$t\overline{t}H$", color="red", ax=ax[0])
		
		MC_all = []
		for samps in keyOrder:
			MC_all.append(mcSamps[samps]["hists"][key])
		MC_summed = sum(MC_all)
		hep.histplot((dataCounts[key]/MC_summed, dataBins), yerr=np.sqrt(dataCounts[key]/5)/np.abs(MC_summed), histtype="errorbar", color="black", ax=ax[1])
		# ~ hep.histplot((MC_summed,dataBins), histtype="band",color="b", label=r"uncertainties",yerr=symmetric, ax=ax[0])
		# ~ hep.histplot((np.ones(len(dataBins)-1),dataBins), histtype="band",color="b", label=r"MC_stat",yerr=dataCounts[key]/MC_summed**2*symmetric, ax=ax[1])
		# binsize = dataBins[1]-dataBins[0]
		# errorbins = dataBins[:-1]+binsize/2
		# ax[0].fill_between(x=errorbins,step="mid",facecolor="none",y1=(MC_summed-unc_down),y2=(MC_summed+unc_up),edgecolor="darkblue",linewidth=0.0,hatch="///",label="stat.+theo.\n+sys.")
		# ax[1].fill_between(x=errorbins,step="mid",facecolor="green",y1=(MC_summed-unc_down)/MC_summed,y2=(MC_summed+unc_up)/MC_summed,edgecolor="gold",linewidth=0.0,label="stat.+theo.+sys.")
		# ax[1].fill_between(x=errorbins,step="mid",facecolor="darkblue",y1=(MC_summed-sysTheo_unc_down)/MC_summed,y2=(MC_summed+sysTheo_unc_up)/MC_summed,edgecolor="green",linewidth=0.0,label="theo.+sys.")
		# ax[1].fill_between(x=errorbins,step="mid",facecolor="gold",y1=(MC_summed-sys_unc_down)/MC_summed,y2=(MC_summed+sys_unc_up)/MC_summed,edgecolor="yellow",linewidth=0.0,label="sys.")
		# ~ ax[1].fill_between(x=errorbins,step="mid",facecolor="darkgreen",y1=(MC_summed-sys_unc_down)/MC_summed,y2=(MC_summed+sys_unc_up)/MC_summed,hatch="///",edgecolor="yellow",linewidth=0.0)
		# ~ print("MCsummed",MC_summed)
		
		ax[0].set_ylabel("Counts")
		ax[1].set_ylabel("Data/MC")
		ax[1].axhline(y=1, xmin=0, xmax=12, color="red",linestyle="--")
		ax[0].legend(prop={"size":20},ncol=3)
		if log:
			ax[0].set_yscale("log")
		ax[1].set_xlabel(f"{betterNames[var]}",size=20)
		ax[0].set_ylim(bottom = 1)
		ax[1].set_ylim(top = 1.2)
		ax[1].set_ylim(bottom = 0.8)
		plt.tight_layout(pad=0.1)
		hep.plot.yscale_legend(ax=ax[0])
		ax[1].legend(loc="best",prop={'size': 14},ncol=3)
		plt.savefig(f"{Output}/my_plots/{key}/{var}_{key}.pdf")
		plt.close("all")
		
		print(var, key, "total counts:", sum(MC_summed))


if "all" in var_args:
	for i in betterNames.keys():
		plotter(i,output,log)
elif "factory" in var_args:
	for i in var_argNames.keys():
		if "c1_" not in i or "c2_" not in i:
			plotter(i,output,log)
			
elif "btagger" in var_args:
	for i in categories:
		btag = i[-1]
		# ~ print(btag)
		if btag == "R":
			for j in betterNames.keys():
				# ~ print(j)
				if "c1_R_" in j: 
					plotter(j,output,log,cats=[i])
				elif "c2_R_" in j: 
					plotter(j,output,log,cats=[i])
				elif "Lepton" in j:
					plotter(j,output,log,cats=[i])
				elif "nJets" in j:
					plotter(j,output,log,cats=[i])
				elif "nBJets_R" in j:
					plotter(j,output,log,cats=[i])
				elif "Rbb_min_R" in j:
					plotter(j,output,log,cats=[i])
				
		elif btag == "N":
			for j in betterNames.keys():
				# ~ print(j)
				if "c1_PN_" in j: 
					plotter(j,output,log,cats=[i])
				elif "c2_PN_" in j: 
					plotter(j,output,log,cats=[i])
				elif "Lepton" in j:
					plotter(j,output,log,cats=[i])
				elif "nJets" in j:
					plotter(j,output,log,cats=[i])
				elif "nBJets_PN" in j:
					plotter(j,output,log,cats=[i])
				elif "Rbb_min_PN" in j:
					plotter(j,output,log,cats=[i])
				
		elif btag == "F":
			for j in betterNames.keys():
				# ~ print(j)
				if "c1_DF" in j: 
					plotter(j,output,log,cats=[i])
				elif "c2_DF" in j: 
					plotter(j,output,log,cats=[i])
				elif "Lepton" in j:
					plotter(j,output,log,cats=[i])
				elif "nJets" in j:
					plotter(j,output,log,cats=[i])
				elif "nBJets_DF" in j:
					plotter(j,output,log,cats=[i])
				elif "Rbb_min_DF" in j:
					plotter(j,output,log,cats=[i])
else:
	print("Test1")
	print(betterNames.keys())
	for i in betterNames.keys():
		for j in var_args:
			print(var_argNames[j], i)
			if var_argNames[j] in i:
				print("Test")
				plotter(i,output,log)
