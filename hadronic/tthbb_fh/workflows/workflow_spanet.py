import os
import yaml
import awkward as ak
import numpy as np
from dask.distributed import get_worker

from .workflow import ttHbbFullyHadronicProcessor


class SpanetInferenceProcessor(ttHbbFullyHadronicProcessor):
    """Run a SPANet ONNX classifier and write the EVENT/signal probability
    to ``self.events.spanet_output``.

    Inputs are driven by the ``event.yaml`` config that sits next to the
    ``.onnx`` file (same convention as the standalone notebook script).
    """

    def __init__(self, cfg) -> None:
        super().__init__(cfg=cfg)
        if "spanet" not in self.params.ml_models:
            raise ValueError(
                "Key `spanet` not found in parameters of `ml_models` dictionary. Please specify the path to the ONNX model and the event config."
            )
        if "model_file" not in self.params.ml_models["spanet"]:
            raise ValueError("Key `model_file` not found in `spanet` workflow options.")
        if "event_file" not in self.params.ml_models["spanet"]:
            raise ValueError("Key `event_file` not found in `spanet` workflow options.")
        if not self.params.ml_models["spanet"]["model_file"].endswith(".onnx"):
            raise ValueError("Key `model_file` should be the path of an ONNX model.")

        config_path = self.params.ml_models["spanet"]["event_file"]
        if not os.path.isfile(config_path):
            raise FileNotFoundError(f"Expected SPANet event config at {config_path}")
        with open(config_path, "r") as f:
            event_cfg = yaml.safe_load(f)

        self.jet_inputs = event_cfg["INPUTS"].get("SEQUENTIAL", {}).get("Jet", {}) or {}
        global_inputs = event_cfg["INPUTS"].get("GLOBAL", {}) or {}
        self.met_inputs = global_inputs.get("Met", {}) or {}
        self.event_inputs = global_inputs.get("Event", {}) or {}

        self.n_jets_max = self.params.ml_models["spanet"].get("n_jets_max", 16)

    def define_common_variables_after_presel(self, variation):
        super().define_common_variables_after_presel(variation=variation)

        wp_dict = self.params.btagging.working_point[self._year].get("btagging_WP", {}) or {}
        algo = self.params.btagging.working_point[self._year]["btagging_algorithm"]
        for wp, val in wp_dict.items():
            field = f"btag_{wp}"
            if field in self.events.JetGood.fields:
                continue
            self.events["JetGood"] = ak.with_field(
                self.events["JetGood"],
                ak.values_astype(self.events.JetGood[algo] > val, int),
                field,
            )

    def _resolve_jet_field(self, yaml_name):
        algo = self.params.qg_tagging.working_point[self._year]["qg_tagging_algorithm"]
        if yaml_name == "btag":
            return algo
        if yaml_name == "btag_QvG":
            return algo[:-1] + "QG" if algo.endswith("B") else algo + "QG"
        return yaml_name

    @staticmethod
    def _maybe_log_normalize(arr, normalization):
        if normalization == "log_normalize":
            return np.log1p(arr)
        return arr

    def _global_array(self, obj, yaml_name, n_events):
        """Read a per-event scalar from ``obj``, returning zeros if absent."""
        if obj is not None and yaml_name in obj.fields:
            return ak.to_numpy(obj[yaml_name]).astype(np.float32)
        return np.zeros(n_events, dtype=np.float32)

    def process_extra_after_presel(self, variation) -> ak.Array:
        super().process_extra_after_presel(variation)

        try:
            worker = get_worker()
        except ValueError:
            worker = None

        if worker is None:
            import onnxruntime as ort
            sess_options = ort.SessionOptions()
            sess_options.graph_optimization_level = ort.GraphOptimizationLevel.ORT_ENABLE_ALL
            sess_options.intra_op_num_threads = 1
            model_session = ort.InferenceSession(
                self.workflow_options["spanet"]["model_file"],
                sess_options=sess_options,
                providers=["CPUExecutionProvider"],
            )
        else:
            model_session = worker.data["model_session_spanet"]

        n_events = len(self.events)

        jets_padded = ak.zip(
            {
                jet_input: ak.fill_none(
                    ak.pad_none(
                        self.events.JetGood[jet_input],
                        self.n_jets_max,
                        clip=True,
                    ),
                    0,
                )
                for jet_input in self.jet_inputs
            }
        )

        jet_cols = [
            self._maybe_log_normalize(
                ak.to_numpy(jets_padded[name]).astype(np.float32), norm
            )
            for name, norm in self.jet_inputs.items()
        ]
        jet_data = np.stack(jet_cols, axis=2).astype(np.float32)
        jet_mask = ak.to_numpy(jets_padded["pt"] != 0)

        met_cols = [
            self._maybe_log_normalize(
                self._global_array(self.events.MET, name, n_events), norm
            )
            for name, norm in self.met_inputs.items()
        ]
        met_data = np.stack(met_cols, axis=1)[:, None, :].astype(np.float32)

        event_cols = []
        for name, norm in self.event_inputs.items():
            field = "JetGood_Ht" if name == "ht" else name
            arr = ak.to_numpy(self.events[field]).astype(np.float32)
            event_cols.append(self._maybe_log_normalize(arr, norm))
        event_data = np.stack(event_cols, axis=1)[:, None, :].astype(np.float32)

        global_mask = np.ones((n_events, 1), dtype=bool)

        output_names = self.params.ml_models["spanet"]["output_names"]
        outputs = model_session.run(
            input_feed={
                "Jet_data": jet_data,
                "Jet_mask": jet_mask,
                "Met_data": met_data,
                "Met_mask": global_mask,
                "Event_data": event_data,
                "Event_mask": global_mask,
            },
            output_names=output_names,
        )

        # Add one branch for each output node
        outputs_zipped = dict(zip(output_names, outputs))
        self.events["spanet_output"] = ak.zip(
            {
                key.split("/")[-1]: ak.from_numpy(value[:,1]) for key, value in outputs_zipped.items()
            }
        )
