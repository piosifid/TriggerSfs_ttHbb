BASE_FOLDER=/work/mmarcheg/ttHbb/pocketcoffea-tth-configs/configs/ttHbb-Run2/btagSF_calibration

pocket-coffea run --cfg $BASE_FOLDER/config_2016_PostVFP.py -ro $BASE_FOLDER/params/run_options_T3_CH_PSI.yaml -o btagSF_calibration_2016_PostVFP -e dask@T3_CH_PSI