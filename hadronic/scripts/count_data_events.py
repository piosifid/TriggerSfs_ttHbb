from pathlib import Path
from coffea.util import load
from omegaconf import OmegaConf
from pocket_coffea import parameters

filename_2024 = "/eos/user/m/mmarcheg/ttHbb/run3/fullyhadronic/apply_btagsf/fixed_wp_2024/output_all.coffea"
filename_2022_2023 = "/eos/user/m/mmarcheg/ttHbb/run3/fullyhadronic/apply_btagsf/fixed_wp_2022_2023/output_all.coffea"

if __name__ == "__main__":
    # Load the coffea files
    data_2024 = load(filename_2024)
    data_2022_2023 = load(filename_2022_2023)

    # Print data datasets
    data_datasets_2024 = [dataset for dataset in data_2024["cutflow"]["7j2b"].keys() if "JetMET" in dataset]
    data_datasets_2022_2023 = [dataset for dataset in data_2022_2023["cutflow"]["7j2b"].keys() if "JetMET" in dataset]

    print("Data datasets in 2024 dataset:")
    for dataset in data_datasets_2024:
        print(f" - {dataset}")
    print("Data datasets in 2022+2023 dataset:")
    for dataset in data_datasets_2022_2023:
        print(f" - {dataset}")


    # Count the number of events in each dataset
    ndata_2024 = sum([data_2024["cutflow"]["7j2b"][dataset][sample]["nominal"] for dataset in data_2024["cutflow"]["7j2b"].keys() for sample in data_2024["cutflow"]["7j2b"][dataset].keys() if "JetMET" in dataset and sample.startswith("DATA")])
    ndata_2022_2023 = sum([data_2022_2023["cutflow"]["7j2b"][dataset][sample]["nominal"] for dataset in data_2022_2023["cutflow"]["7j2b"].keys() for sample in data_2022_2023["cutflow"]["7j2b"][dataset].keys() if "JetMET" in dataset and sample.startswith("DATA")])

    # Load dict with luminosities from file pocket_coffea/parameters/lumi.yaml existing in the environment
    print("Loading Run 3 luminosity information from file...")
    filepath = Path(parameters.__file__).parent / "lumi.yaml"
    lumi_dict = OmegaConf.load(filepath)["lumi"]["picobarns"]

    print(f"Number of events in 2024 dataset: {ndata_2024}")
    print(f"Number of events in 2022+2023 dataset: {ndata_2022_2023}")
    print(f"Total luminosity for 2024 dataset: {lumi_dict['2024']['tot']} pb^-1")
    lumi_2022_2023 = sum([lumi_dict[year]["tot"] for year in lumi_dict.keys() if year.startswith("2022") or year.startswith("2023")])
    print(f"Total luminosity for 2022+2023 dataset: {lumi_2022_2023} pb^-1")
    ratio_events = ndata_2024 / ndata_2022_2023 if ndata_2022_2023 > 0 else float('inf')
    ratio_lumi = lumi_dict['2024']['tot'] / lumi_2022_2023 if lumi_2022_2023 > 0 else float('inf')
    print("Ratio of number of events (2024 / 2022+2023): {:.2f}".format(ratio_events))
    print("Ratio of luminosities (2024 / 2022+2023): {:.2f}".format(ratio_lumi))


    ndata_2024_expected = ndata_2022_2023 * ratio_lumi
    ndata_2024_missing = ndata_2024_expected - ndata_2024
    ndata_2024_missing_percentage = 100 * ndata_2024_missing / ndata_2024_expected if ndata_2024_expected > 0 else float('inf')
    print(f"Expected number of events in 2024 dataset based on luminosity scaling: {ndata_2024_expected:.2f}")
    print(f"Missing number of events in 2024 dataset based on luminosity scaling: {ndata_2024_missing:.2f}")
    print(f"Missing percentage of events in 2024 dataset based on luminosity scaling: {ndata_2024_missing_percentage:.2f} %")
