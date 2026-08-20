from pocket_coffea.lib.hist_manager import Axis, HistConf

def btag_sf_hist(colName):
    btagHistConf =  HistConf(
        axes=[
            Axis(
                coll=colName, 
                field="pt", 
                bins=[20., 24.8, 39.2, 63.2, 96.8, 140., 192.8, 255.2, 327.2, 408.8, 500.], 
                label=colName+" pT", 
                pos=None), 
            Axis(
                coll=colName, 
                field="abseta", 
                bins=[0,0.025,0.1,0.225,0.4,0.625,0.9,1.225,1.6,2.025,2.5], 
                label=colName+" eta", 
                pos=None),
            Axis(
                coll=colName, 
                field="hadronFlavour", 
                bins=[-0.5, 3.5, 4.5, 5.5], 
                label=colName+" flav", 
                pos=None)
        ],
        no_weights=True
    )
    return btagHistConf