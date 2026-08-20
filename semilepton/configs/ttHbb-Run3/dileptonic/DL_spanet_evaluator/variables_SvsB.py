from pocket_coffea.parameters.histograms import Axis, HistConf, count_hist
import math

variables_histos = {

#########################
# high level variable histograms

    "deltaRbb_min" : HistConf([
        Axis(
            coll="events", 
            field="deltaRbb_min", 
            bins=20, start=0, stop=4,
            label="min$(\Delta R_{bb})$"
        )
    ]),       
    "mbb_dRmin" : HistConf([
        Axis(
            coll="events", 
            field="mbb_dRmin", 
            bins=50, start=0, stop=500,
            label=r"$m_{bb}(\text{closest in }\Delta R)$"
        )
    ]),        
    # "mHiggsCandidate" : HistConf([
    #     Axis(
    #         coll="events", 
    #         field="mHiggsCandidate", 
    #         bins=50, start=0, stop=500,
    #         label=r"$m_\text{H candidate}$"
    #     )
    # ]),          
    # "mHiggsNone" : HistConf([
    #     Axis(
    #         coll="events", 
    #         field="mHiggsNone", 
    #         bins=51, start=-10, stop=500,
    #         label=r"$m_\text{H candidate}$"
    #     )
    # ]),      

    "spascore_TTH_Hto2B" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="Signal", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier score TTH_Hto2B"
        )
    ]),        
    "spascore_TTH_Hto2B_fineBins" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="Signal", 
            bins=500, start=0, stop=1,
            label=r"spanet classifier score TTH_Hto2B"
        )
    ]),    

##########################
# count histograms
  
    "nPVs" : HistConf([
        Axis(
            coll="PV", 
            field="npvsGood", 
            bins=101, start=-0.5, stop=100.5,
            label="$N_{vertices}$"
        )
    ]),
    "nJets": HistConf([
        Axis(
            coll="events", 
            field="nJetGood", 
            bins=11, start=1.5, stop=12.5,
            label="$N_{jets}$"
        )
    ]),
    "nBJets": HistConf([
        Axis(
            coll="events", 
            field="nBJetGood", 
            bins=9, start=-0.5, stop=8.5,
            label=r"$N_\text{b-jets}$"
        )
    ]),
    "nMuons": HistConf([
        Axis(
            coll="events", 
            field="nMuonGood", 
            bins=3, start=-0.5, stop=2.5,
            label=r"$N_\text{muons}$"
        )
    ]),

##########################
# lepton histograms
  
    "lepton_1_pt": HistConf([
        Axis(
            coll="LeptonGood", 
            field="pt",
            pos=0, 
            bins=30, start=0, stop=300,
            label=r"$p_{T}^{\text{leading }\ell}$ [GeV]"
        )
    ]),
    "lepton_1_eta": HistConf([
        Axis(
            coll="LeptonGood", 
            field="eta",
            pos=0, 
            bins=25, start=-2.5, stop=2.5,
            label=r"$\eta_{\text{leading }\ell}$"
        )
    ]),
    "lepton_1_phi": HistConf([
        Axis(
            coll="LeptonGood", 
            field="phi",
            pos=0, 
            bins=32, start=-math.pi, stop=math.pi,
            label=r"$\phi_{\text{leading }\ell}$"
        )
    ]),
    "lepton_2_pt": HistConf([
        Axis(
            coll="LeptonGood", 
            field="pt",
            pos=1, 
            bins=30, start=0, stop=300,
            label=r"$p_{T}^{\text{trailing }\ell}$ [GeV]"
        )
    ]),
    "lepton_2_eta": HistConf([
        Axis(
            coll="LeptonGood", 
            field="eta",
            pos=1, 
            bins=25, start=-2.5, stop=2.5,
            label=r"$\eta_{\text{trailing }\ell}$"
        )
    ]),
    "lepton_2_phi": HistConf([
        Axis(
            coll="LeptonGood", 
            field="phi",
            pos=1, 
            bins=32, start=-math.pi, stop=math.pi,
            label=r"$\phi_{\text{trailing }\ell}$"
        )
    ]),

##########################
# jet histograms

    "jet_1_pt": HistConf([
        Axis(
            coll="JetGood", 
            field="pt",
            pos=0, 
            bins=30, start=0, stop=300,
            label=r"$p_{T}^\text{leading jet}$ [GeV]"
        )
    ]),
    "jet_1_eta": HistConf([
        Axis(
            coll="JetGood", 
            field="eta",
            pos=1, 
            bins=25, start=-2.5, stop=2.5,
            label=r"$\eta_\text{leading jet}$"
        )
    ]),
    "jet_1_phi": HistConf([
        Axis(
            coll="JetGood", 
            field="phi",
            pos=1, 
            bins=32, start=-math.pi, stop=math.pi,
            label=r"$\phi_\text{leading jet}$"
        )
    ]),
    "bjet_1_pt": HistConf([
        Axis(
            coll="BJetGood", 
            field="pt",
            pos=0, 
            bins=30, start=0, stop=300,
            label=r"$p_{T}^\text{leading b-jet}$ [GeV]"
        )
    ]),
    "bjet_1_eta": HistConf([
        Axis(
            coll="JetGood", 
            field="eta",
            pos=1, 
            bins=25, start=-2.5, stop=2.5,
            label=r"$\eta_\text{leading b-jet}$"
        )
    ]),
    "bjet_1_phi": HistConf([
        Axis(
            coll="JetGood", 
            field="phi",
            pos=1, 
            bins=32, start=-math.pi, stop=math.pi,
            label=r"$\phi_\text{leading b-jet}$"
        )
    ]),

##########################
# met histograms

    "puppimet_pt": HistConf([
        Axis(
            coll="PuppiMET", 
            field="pt",
            bins=30, start=0, stop=300,
            label="$p_{T}^{miss}$ [GeV]"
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