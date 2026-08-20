for cfg in datasets/trigger_sf/datasets_definitions_*; do
	pocket-coffea build-datasets --cfg "$cfg" -o -bs T1_DE_KIT_Disk -bs T1_DE_KIT_Tape -bs T1_FR_CCIN2P3_Disk -bs T1_RU_JINR_Disk -bs T1_UK_RAL_Disk -bs T1_US_FNAL_Disk -bs T2_DE_RWTH -bs T2_PL_Swierk -bs T2_UK_London_IC -bs T2_US_Wisconsin -bs T2_BR_SPRACE -bs T2_RU_ITEP -bs T2_ES_CIEMAT -bs T2_IN_TIFR -bs T2_PL_Cyfronet -bs T2_BE_UCL -bs T2_CN_IHEP -bs T2_CN_IHEP_SE01 -bs T2_CN_IHEP_SE02 -bs T2_CN_IHEP_DCADISK -bs T2_DE_DESY -bs T2_UA_KIPT
	# Alternative if the above command does not work
	# pocket-coffea build-datasets --cfg "$cfg" -o -rs 'T[123]_(CH|US)_\w+' -bs T1_US_FNAL -bs T1_DE_KIT -bs T2_US_Wisconsin -bs T2_US_Florida -bs T3_US_Rutgers
done
