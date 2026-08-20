pocket-coffea build-datasets \
    --cfg ../../../../common_datasets/samples_UL18_DL.json \
    -k ttHTobb \
    -k TTbb_4f_TTTo2L2Nu \
    -k TTbb_4f_TTToSemiLeptonic \
    -k TTTo2L2Nu \
    -k TTToSemiLeptonic \
    -k ST_s-channel_4f_leptonDecays \
    -k ST_t-channel_top_4f_InclusiveDecays \
    -k ST_t-channel_antitop_4f_InclusiveDecays \
    -k ST_tW_top_5f_NoFullyHadronicDecays \
    -k ST_tW_antitop_5f_NoFullyHadronicDecays \
    -k DYJetsToLL_M-10to50 \
    -k DYJetsToLL_M-50 \
    -k DATA_MuonEG \
    -k DATA_DoubleMuon \
    -k DATA_DoubleEle \
    -k DATA_SingleMuon \
    -k DATA_SingleEle \
    -o  \
    -p 12
    # -bs T1_DE_KIT_Disk \
    # -bs T1_FR_CCIN2P3_Disk \
    # -bs T1_IT_CNAF_Disk \
    # -bs T1_RU_JINR_Disk \
    # -bs T1_UK_RAL_Disk \
    # -rs 'T[123]_(FR|IT|DE|BE|CH|UK)_\w+'\