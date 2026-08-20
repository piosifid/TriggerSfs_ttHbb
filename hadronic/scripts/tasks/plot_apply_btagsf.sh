#!/bin/bash

histos=(
#    nJets
#    nBJets
#    nLeptons
#    jet_eta_1
#    jet_pt_1
#    jet_phi_1
#    jet_eta_2
#    jet_pt_2
#    jet_phi_2
#    jet_eta_3
#    jet_pt_3
#    jet_phi_3
#    jet_eta_4
#    jet_pt_4
#    jet_phi_4
    jet_eta_5
    jet_pt_5
    jet_phi_5
    jet_eta_6
    jet_pt_6
    jet_phi_6
    bjet_eta_1
    bjet_pt_1
    bjet_phi_1
    bjet_eta_2
    bjet_pt_2
    bjet_phi_2
    bjet_eta_3
    bjet_pt_3
    bjet_phi_3
    bjet_eta_4
    bjet_pt_4
    bjet_phi_4
    bjet_eta_5
    bjet_pt_5
    bjet_phi_5
    bjet_eta_6
    bjet_pt_6
    bjet_phi_6
    jet_btagPNetQvG_1
    jet_btagUParTAK4QvG_1
    jet_btagPNetQvG_2
    jet_btagUParTAK4QvG_2
    jet_btagPNetQvG_3
    jet_btagUParTAK4QvG_3
    jet_btagPNetQvG_4
    jet_btagUParTAK4QvG_4
    jet_btagPNetQvG_5
    jet_btagUParTAK4QvG_5
    jet_btagPNetQvG_6
    jet_btagUParTAK4QvG_6
    bjet_btagPNetQvG_1
    bjet_btagUParTAK4QvG_1
    bjet_btagPNetQvG_2
    bjet_btagUParTAK4QvG_2
    bjet_btagPNetQvG_3
    bjet_btagUParTAK4QvG_3
    bjet_btagPNetQvG_4
    bjet_btagUParTAK4QvG_4
    bjet_btagPNetQvG_5
    bjet_btagUParTAK4QvG_5
    bjet_btagPNetQvG_6
    bjet_btagUParTAK4QvG_6
    PuppiMET_pt
    PuppiMET_phi
    jets_Ht
    npvsGood
    jets_Ht_vs_npvsGood
)

for histo in "${histos[@]}"; do
    make-plots -i output_all.coffea -o plots_v2 --overwrite -oh "$histo"
done
