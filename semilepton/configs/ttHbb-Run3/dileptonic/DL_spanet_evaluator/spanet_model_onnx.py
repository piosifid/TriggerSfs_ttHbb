### HELPERS FOR POCKET COFFEA ###

import numpy as np
import onnxruntime as onnx
# from spanet.network.prediction_selection import extract_predictions
# from spascripts import *
import yaml
import awkward as ak


### For SPANet integration into PocketCoffea. Will become part of spascripts after testing.
### Large parts of the code have been provided by Matteo Marchegiani
class spanet_model:
    def __init__(self, path2onnx, path2eventfile, events, padding):

        ### Load all input parameters
        self.path2onnx, self.path2eventfile = path2onnx, path2eventfile
        self.events, self.padding = events, padding

        ### Initialize ONNX session and load the event file
        self.model_session = self.init_session()
        self.eventfile = self.load_eventfile()

        ### Initialize input feed and fill it with data
        self.input_feed = {}
        self.build_sequential()
        self.build_global()

        ### Run session and build assignments
        self.session_output = self.run_session()
        # self.indices = self.build_assignments()

    def init_session(self):
        session_options = onnx.SessionOptions()
        session_options.graph_optimization_level = onnx.GraphOptimizationLevel.ORT_ENABLE_ALL
        session_options.intra_op_num_threads = 1
        model_session = onnx.InferenceSession(
            self.path2onnx,
            sess_options = session_options,
            providers = ["CPUExecutionProvider"]
        )
        return model_session

    def load_eventfile(self):
        with open(self.path2eventfile) as infile:
            ef = yaml.safe_load(infile)
        return ef

    def build_sequential(self):
        features = self.eventfile["INPUTS"]["SEQUENTIAL"]
        ### Not clear what name has been given to sequential input: "Momenta", "JetGood", etc..
        for seqname in features.keys():
            # seqname = list(features.keys())[0]
            # tempfeatures = features[seqname]
            obj_padded = ak.zip(
                {
                    key: ak.fill_none(
                        ak.pad_none(self.events[seqname][key], self.padding[seqname]), 0
                    ) for key in features[seqname]
                }
            )

            seqdata = np.transpose(
                np.stack(
                    [
                        ak.to_numpy(obj_padded[key]) for key in features[seqname].keys()
                    ]
                ),
                axes = [1, 2, 0]
            ).astype(np.float32)
            # print(seqdata)

            seqmask = ak.to_numpy(obj_padded.pt != 0)
            self.input_feed.update(
                {
                    f"{seqname}_data": seqdata,
                    f"{seqname}_mask": seqmask
                }
            )

    def build_global(self):
        groups = self.eventfile["INPUTS"]["GLOBAL"]
        for group in groups:
            group_data = np.stack(
                [
                    ak.to_numpy(ak.ravel(self.events[group][key])) for key in groups[group].keys()
                ],
                axis = 1
            )[:, None, :].astype(np.float32)
            # print(group, group_data)
            self.input_feed.update(
                {
                    f"{group}_data": group_data,
                    f"{group}_mask": np.ones(shape= [group_data.shape[0], 1]) == 1
                }
            )

    def run_session(self):
        output_names = [output.name for output in self.model_session.get_outputs()]
        outputs = self.model_session.run(
            input_feed = self.input_feed,
            output_names = output_names
        )
        return dict(zip(output_names, outputs))

    # def build_assignments(self):
    #     targets = list(self.eventfile["EVENT"].keys())
    #     assign_prob = [
    #         self.session_output[f"{target}_assignment_probability"] for target in targets
    #     ]
    #     indices = extract_predictions(assign_prob)
    #     outp = {targets[i]: ak.from_regular(indices[i]) for i in range(len(targets))}
    #     return outp


### Some static fucntions
def apply_norm(obj, norm_type):
    x = ak.to_numpy(obj)
    if norm_type == "log_normalize": x = np.log(1 + ak.to_numpy(obj))
    return x
