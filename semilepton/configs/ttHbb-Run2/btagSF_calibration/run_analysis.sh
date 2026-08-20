BASE_FOLDER=/eos/user/m/mmarcheg/ttHbb/pocketcoffea-tth-configs/configs/ttHbb-Run2/btagSF_calibration

pocket-coffea run --cfg $BASE_FOLDER/config_minor_bkg.py -ro $BASE_FOLDER/params/run_options_lxplus.yaml -o btagSF_calibration_minor_bkg -e dask@lxplus