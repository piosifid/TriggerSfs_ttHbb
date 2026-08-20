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
    "spa_sig_score_diff_max_bkg" : HistConf([
        Axis(
            coll="events", 
            field="spanet_class_signal_score_diff", 
            bins=500, start=0, stop=1,
            label=r"spanet classifier ratio ttHbb/(ttHbb+ttbb)"
        )
    ]),    
    "spallr_sig_vs_ttbb" : HistConf([
        Axis(
            coll="spanet_classifier_signal_llrs", 
            field="llr_sig_vs_ttbb", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier ratio ttHbb/(ttHbb+ttbb)"
        )
    ]),    
    "spallr_sig_vs_ttbb_scaled" : HistConf([
        Axis(
            coll="spanet_classifier_signal_llrs", 
            field="llr_sig_vs_ttbb_scaled", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier ratio 2(ttHbb/(ttHbb+ttbb)-0.5)"
        )
    ]),    
    "spallr_sig_vs_ttbb_ttb" : HistConf([
        Axis(
            coll="spanet_classifier_signal_llrs", 
            field="llr_sig_vs_ttbb_ttb", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier ratio ttHbb/(ttHbb+ttbb+ttb)"
        )
    ]),    
    "spallr_sig_vs_ttbb_ttb_scaled" : HistConf([
        Axis(
            coll="spanet_classifier_signal_llrs", 
            field="llr_sig_vs_ttbb_ttb_scaled", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier ratio 2(ttHbb/(ttHbb+ttbb+ttb)-0.5)"
        )
    ]),    
    "spallr_sig_vs_ttB" : HistConf([
        Axis(
            coll="spanet_classifier_signal_llrs", 
            field="llr_sig_vs_ttB", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier ratio ttHbb/(ttHbb+ttB)"
        )
    ]),    
    "spallr_sig_vs_ttB_scaled" : HistConf([
        Axis(
            coll="spanet_classifier_signal_llrs", 
            field="llr_sig_vs_ttB_scaled", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier ratio 2(ttHbb/(ttHbb+ttB)-0.5)"
        )
    ]),    
    "spascore_ttb" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="ttb", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier score ttb"
        )
    ]),    
    "spascore_ttbb" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="ttbb", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier score ttbb"
        )
    ]),    
    "spascore_tt2b" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="tt2b", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier score tt2b"
        )
    ]),    
    "spascore_ttC" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="ttC", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier score ttC"
        )
    ]),    
    "spascore_ttLF" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="ttLF", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier score ttLF"
        )
    ]),    
    "spascore_TTH_Hto2B" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="TTH", 
            bins=50, start=0, stop=1,
            label=r"spanet classifier score TTH_Hto2B"
        )
    ]),    
    "spascore_quantile_ttb" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="ttb", 
            bins=[0., 0.147, 0.159, 0.17, 0.181, 0.197, 0.215, 0.243, 0.291, 0.389, 1.],
            label=r"spanet classifier score ttb"
        )
    ]),    
    "spascore_quantile_ttbb" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="ttbb", 
            bins=[0., 0.027, 0.036, 0.045, 0.056, 0.071, 0.088, 0.113, 0.157, 0.272, 1.],
            label=r"spanet classifier score ttbb"
        )
    ]),    
    "spascore_quantile_tt2b" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="tt2b", 
            bins=[0., 0.024, 0.035, 0.048, 0.063, 0.082, 0.113, 0.154, 0.225, 0.39, 1.],
            label=r"spanet classifier score tt2b"
        )
    ]),    
    "spascore_quantile_ttC" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="ttC", 
            bins=[0., 0.151, 0.207, 0.242, 0.27,  0.297, 0.325, 0.353, 0.384, 0.424, 1.],
            label=r"spanet classifier score ttC"
        )
    ]),    
    "spascore_quantile_ttLF" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="ttLF", 
            bins=[0., 0.205, 0.279, 0.328, 0.369, 0.408, 0.443, 0.477, 0.511, 0.547, 1.],
            label=r"spanet classifier score ttLF"
        )
    ]),    
    "spascore_quantile_TTH_Hto2B" : HistConf([
        Axis(
            coll="spanet_classifier_scores", 
            field="TTH", 
            bins=[0., 0.093, 0.148, 0.22,  0.311, 0.416, 0.523, 0.63,  0.734, 0.848, 1.],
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