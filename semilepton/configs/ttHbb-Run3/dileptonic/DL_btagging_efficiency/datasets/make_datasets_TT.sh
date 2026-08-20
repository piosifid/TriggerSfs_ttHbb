pocket-coffea build-datasets \
    --cfg samples_2024_DL_MC.json \
    -k TTTo2L2Nu \
    -k TTToLNu2Q \
    -k TTBBto2L2Nu \
    -k TTBBtoLNu2Q \
    -k TTH-Hto2B \
    -k TbarWplusto2L2Nu \
    -k TWminusto2L2Nu \
    -bs T1_DE_KIT_Disk \
    -bs T1_FR_CCIN2P3_Disk \
    -bs T1_IT_CNAF_Disk \
    -bs T1_RU_JINR_Disk \
    -bs T1_UK_RAL_Disk \
    -rs 'T[123]_(FR|IT|DE|BE|CH|UK)_\w+'\
    -bs T3_CH_PSI \
    -o  
    # -bs T2_DE_DESY \
    # -bs T2_US_MIT \
    # -ws T2_ES_CIEMAT \
    # -ws T2_BE_UCL \
