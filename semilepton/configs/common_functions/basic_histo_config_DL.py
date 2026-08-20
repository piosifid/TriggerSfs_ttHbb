from pocket_coffea.parameters.histograms import Axis, HistConf, count_hist
import math

basic_DL_histograms = {

#########################
# high level variable histograms

    # "deltaRbb_min" : HistConf([
    #     Axis(
    #         coll="events", 
    #         field="deltaRbb_min", 
    #         bins=20, start=0, stop=4,
    #         label=r"min$(\Delta R_{bb})$"
    #     )
    # ]),       
    # "mbb_dRmin" : HistConf([
    #     Axis(
    #         coll="events", 
    #         field="mbb_dRmin", 
    #         bins=50, start=0, stop=500,
    #         label=r"$m_{bb}(\mathrm{closest in\,\,}\Delta R)$"
    #     )
    # ]),    

##########################
# count histograms
  
    "nPVs" : HistConf([
        Axis(
            coll="PV", 
            field="npvsGood", 
            bins=101, start=-0.5, stop=100.5,
            label=r"$N_{vertices}$"
        )
    ]),
    "nJets": HistConf([
        Axis(
            coll="events", 
            field="nJetGood", 
            bins=11, start=1.5, stop=12.5,
            label=r"$N_{jets}$"
        )
    ]),
    "nBJets": HistConf([
        Axis(
            coll="events", 
            field="nBJetGood", 
            bins=9, start=-0.5, stop=8.5,
            label=r"$N_\mathrm{b-jets}$"
        )
    ]),
    "nMuons": HistConf([
        Axis(
            coll="events", 
            field="nMuonGood", 
            bins=3, start=-0.5, stop=2.5,
            label=r"$N_\mathrm{muons}$"
        )
    ]),

##########################
# lepton histograms
  
     "leptons_pt": HistConf([
        Axis(
            coll="LeptonGood", 
            field="pt", 
            bins=30, start=0, stop=300,
            label=r"$p_{T}^{\mathrm{leading\,\,}\ell}$ [GeV]"
        )
    ]),

    "lepton_1_pt": HistConf([
        Axis(
            coll="LeptonGood", 
            field="pt",
            pos=0, 
            bins=30, start=0, stop=300,
            label=r"$p_{T}^{\mathrm{leading\,\,}\ell}$ [GeV]"
        )
    ]),
    "lepton_1_eta": HistConf([
        Axis(
            coll="LeptonGood", 
            field="eta",
            pos=0, 
            bins=25, start=-2.5, stop=2.5,
            label=r"$\eta_{\mathrm{leading\,\,}\ell}$"
        )
    ]),
    "lepton_1_phi": HistConf([
        Axis(
            coll="LeptonGood", 
            field="phi",
            pos=0, 
            bins=32, start=-math.pi, stop=math.pi,
            label=r"$\phi_{\mathrm{leading\,\,}\ell}$"
        )
    ]),
    "lepton_2_pt": HistConf([
        Axis(
            coll="LeptonGood", 
            field="pt",
            pos=1, 
            bins=30, start=0, stop=300,
            label=r"$p_{T}^{\mathrm{trailing\,\,}\ell}$ [GeV]"
        )
    ]),
    "lepton_2_eta": HistConf([
        Axis(
            coll="LeptonGood", 
            field="eta",
            pos=1, 
            bins=25, start=-2.5, stop=2.5,
            label=r"$\eta_{\mathrm{trailing\,\,}\ell}$"
        )
    ]),
    "lepton_2_phi": HistConf([
        Axis(
            coll="LeptonGood", 
            field="phi",
            pos=1, 
            bins=32, start=-math.pi, stop=math.pi,
            label=r"$\phi_{\mathrm{trailing\,\,}\ell}$"
        )
    ]),

##########################
# jet histograms

    "jets_pt": HistConf([
        Axis(
            coll="JetGood", 
            field="pt",
            bins=30, start=0, stop=300,
            label=r"$p_{T}^\mathrm{all\,\,jets}$ [GeV]"
        )
    ]),

    "jet_1_pt": HistConf([
        Axis(
            coll="JetGood", 
            field="pt",
            pos=0, 
            bins=30, start=0, stop=300,
            label=r"$p_{T}^\mathrm{leading\,\,jet}$ [GeV]"
        )
    ]),
    "jet_1_eta": HistConf([
        Axis(
            coll="JetGood", 
            field="eta",
            pos=1, 
            bins=25, start=-2.5, stop=2.5,
            label=r"$\eta_\mathrm{leading\,\,jet}$"
        )
    ]),
    "jet_1_phi": HistConf([
        Axis(
            coll="JetGood", 
            field="phi",
            pos=1, 
            bins=32, start=-math.pi, stop=math.pi,
            label=r"$\phi_\mathrm{leading\,\,jet}$"
        )
    ]),
    "bjets_pt": HistConf([
        Axis(
            coll="BJetGood", 
            field="pt",
            bins=30, start=0, stop=300,
            label=r"$p_{T}^\mathrm{all\,\,b-jets}$ [GeV]"
        )
    ]),
    "bjet_1_pt": HistConf([
        Axis(
            coll="BJetGood", 
            field="pt",
            pos=0, 
            bins=30, start=0, stop=300,
            label=r"$p_{T}^\mathrm{leading\,\,b-jet}$ [GeV]"
        )
    ]),
    "bjet_1_eta": HistConf([
        Axis(
            coll="JetGood", 
            field="eta",
            pos=1, 
            bins=25, start=-2.5, stop=2.5,
            label=r"$\eta_\mathrm{leading\,\,b-jet}$"
        )
    ]),
    "bjet_1_phi": HistConf([
        Axis(
            coll="JetGood", 
            field="phi",
            pos=1, 
            bins=32, start=-math.pi, stop=math.pi,
            label=r"$\phi_\mathrm{leading\,\,b-jet}$"
        )
    ]),

##########################
# met histograms

    "puppimet_pt": HistConf([
        Axis(
            coll="PuppiMET", 
            field="pt",
            bins=30, start=0, stop=300,
            label=r"$p_{T}^{miss}$ [GeV]"
        )
    ]),
    "puppimet_phi": HistConf([
        Axis(
            coll="PuppiMET", 
            field="phi",
            bins=32, start=-math.pi, stop=math.pi,
            label=r"$\phi(\vec{p}_{T}^{miss})$"
        )
    ]),
}