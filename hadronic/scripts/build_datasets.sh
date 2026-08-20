#for cfg in datasets/datasets_definitions_DATA_2023*; do
#for cfg in datasets/datasets_definitions_singletop*; do
#for cfg in datasets/datasets_definitions_ttbb_4FS*; do
#for cfg in datasets/datasets_definitions_ttv*; do
#for cfg in datasets/datasets_definitions_vjets*; do
for cfg in datasets/datasets_definitions_signal*; do
	pocket-coffea build-datasets --cfg "$cfg" -o -rs 'T[123]_(FR|IT|DE|BE|CH|UK|ES|UA|LV|HU|PT)_\w+' -bs T1_DE_KIT_Disk -bs T1_FR_CCIN2P3_Disk -bs T1_US_FNAL_Disk -bs T1_RU_JINR_Disk -bs T1_ES_PIC_Disk
done
