# ttHbb-fully-hadronic
Repository for PocketCoffea configuration files for the ttH(bb) fully hadronic analysis with Run 3 datasets.

## Installation

The `ttHbb-fully-hadronic` package depends on the `pocket_coffea` package. The dependencies are specified in the `pyproject.toml` file. To install this package in editable mode, you need first to clone the GitHub repository, create a `micromamba` environment, activate the environment and install the repository as an editable Python package.
You need to run the following commands:

```bash
git clone git@github.com:mmarchegiani/ttHbb-fully-hadronic.git
micromamba create -n tthbb-fully-hadronic python=3.11 -c conda-forge
micromamba activate tthbb-fully-hadronic
cd ttHbb-fully-hadronic

# Install tthbb-fully-hadronic package in editable mode with optional dependencies
pip install -e .[dev,test,dask]

# Install XRootD python bindings
micromamba install -c conda-forge xrootd

```

### Importing Python modules

After installation, you can import the workflows in your configuration files:
```python
from tthbb_fh.workflows.workflow import ttHbbFullyHadronicProcessor
```

Note that at the end of your Python config file, you need to register the modules that need to be imported by the jobs, for instance:
```python
import tthbb_fh.workflows.workflow as workflow

...

import cloudpickle
cloudpickle.register_pickle_by_value(workflow)
```

### Importing Python configuration

In order to check that the imports in the config files are properly set, you can try to run the following commands in a Python shell:
```python
import config

config
<module 'config' from '/afs/cern.ch/work/m/mmarcheg/ttHbb/ttHbb-fully-hadronic/config.py'>

```

## Create datasets
Example to fetch the single-top semileptonic datasets considering only T2 and T3 sites while blacklisting the `T2_DE_DESY` site:
```bash
pocket-coffea build-datasets --cfg datasets/datasets_definitions_singletop_semileptonic.json -o -rs 'T[23]_(FR|IT|DE|BE|CH|UK)_\w+' -bs T2_DE_DESY
```

## Compute b-tagging efficiencies
In order to apply b-tagging SFs according to the [multiple WP prescription](https://btv-wiki.docs.cern.ch/PerformanceCalibration/fixedWPSFRecommendations/#scale-factor-recommendations-for-event-reweighting) from the BTV group, it is necessary to correct the b-tagging SF by computing the b-tagging efficiency in MC, for each sample, as a function of jet pT, eta and flavour.
The command to compute the b-tagging efficiencies is the following:

```bash
python scripts/produce_btag_eff_plots.py --output-path /path/to/output --plot
```

## Compute trigger scale factors
The scale factors for the fully hadronic triggers need to be computed as a function of some variables: $H_T$, 6th jet $p_T$ and $N_{bjet}$.

### Build datasets
To build the datasets, use the script `scripts/trigger_sf/build_datasets.sh`:
```bash
source scripts/trigger_sf/build_datasets.sh
```
This will create all the datasets with the file sets in the folder `datasets/trigger_sf`.
Now you can use these files in the config to compute trigger SF.

## Define workflow for jet-parton matching
In order to save the provenance label for quarks and perform the jet-parton matching, it is necessary to define custom logic in a dedicated workflow in `workflow_ntuples.py`. You can follow the same logic as in the processor implementing the parton matching in the semileptonic channel (see [parton matching workflow](https://github.com/PocketCoffea/AnalysisConfigs/blob/main/configs/ttHbb/semileptonic/parton_matching/workflow.py)).

## Produce ntuples for SPANet training
To save the ntuples that are used as input to the SPANet training, it is necessary to run a dedicated config file: `config_ntuples.py`.
Note that the ntuples will be saved chunk-by-chunk on the fly, in the folder specified in the workflow options in the config file:
```python
workflow_options = {"parton_jet_min_dR": 0.3,
                    "dump_columns_as_arrays_per_chunk": "root://eoscms.cern.ch//eos/user/m/mmarcheg/ttHbb/ntuples/"},
```
Change the path of `dump_columns_as_arrays_per_chunk` in order to save the ntuples in your folder.

To produce the ntuples, run this command:
```bash
pocket-coffea run --cfg config_ntuples.py -o /path/to/output -e dask@lxplus -ro parameters/run_options.yaml
```

The run options are specified in the `parameters/run_options.yaml` file. In case the jobs are failing because of memory issues, it is possible to increase the memory per worker:
```yaml
mem-per-worker: "8GB" # GB
```

## Post-processing of ntuples
The output ntuples are saved in the specified folder as a set of Parquet files (one for each chunk).
In order to prepare the input dataset in the H5 format accepted by SPANet, there is a series of dedicated scripts in a [separate repository](https://github.com/mmarchegiani/ttHbb_SPANet).