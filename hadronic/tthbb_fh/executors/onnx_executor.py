import os
import shutil
import tempfile
from pocket_coffea.executors.executors_lxplus import DaskExecutorFactory
from dask.distributed import WorkerPlugin, Worker, Client


class OnnxExecutorFactory(DaskExecutorFactory):

    def __init__(self, **kwargs):
        super().__init__(**kwargs)

    def setup(self):
        super().setup()

        # Keep the plugin class local so cloudpickle sends it by value.
        # This avoids worker-side imports of local modules not in PYTHONPATH.
        class WorkerInferenceSessionPlugin(WorkerPlugin):
            def __init__(self, model_path, session_name):
                super().__init__()
                self.model_path = model_path
                self.session_name = session_name
                if self.model_path is None:
                    raise ValueError(f"{self.session_name}: No path to the ONNX model specified.")

            def setup(self, worker: Worker):
                # Stage the model on the worker's local /tmp before
                # initialising the InferenceSession. ORT does many small
                # reads/seeks while parsing; doing them against EOS from
                # 200 workers at once produces seconds of event-loop
                # blocking per worker, which starves scheduler heartbeats.
                local_dir = tempfile.mkdtemp(prefix="ort_model_")
                local_path = os.path.join(
                    local_dir, os.path.basename(self.model_path)
                )
                shutil.copyfile(self.model_path, local_path)

                import onnxruntime as ort

                sess_options = ort.SessionOptions()
                sess_options.graph_optimization_level = ort.GraphOptimizationLevel.ORT_ENABLE_ALL
                sess_options.intra_op_num_threads = 1

                print(f"{self.session_name}: Initialising ONNX Runtime InferenceSession on worker {worker.address} with model {local_path}")
                session = ort.InferenceSession(
                    local_path,
                    sess_options=sess_options,
                    providers=['CPUExecutionProvider'],
                )

                worker.data[f"model_session_{self.session_name}"] = session

        # now setting up and registering the ONNX plugin
        cfg_ml_models = self.run_options.get("ml_models", None)
        if cfg_ml_models is None:
            raise ValueError("Key `ml_models` not found in workflow options. Please specify the path to the ONNX model and the event config.")
        cfg_spanet = cfg_ml_models.get("spanet", None)
        if cfg_spanet is None:
            raise ValueError("Key `spanet` not found in workflow options. Please specify the path to the ONNX model and the event config.")
        self.spanet_model_path = cfg_spanet.get("model_file", None)
        if self.spanet_model_path is None:
            raise ValueError("Key `model_file` not found in `spanet` workflow options.")
        inference_session_plugin = WorkerInferenceSessionPlugin(self.spanet_model_path, "spanet")
        # Registering the session plugin
        self.dask_client.register_worker_plugin(inference_session_plugin)


def get_executor_factory(executor_name, **kwargs):
    return OnnxExecutorFactory(**kwargs)
