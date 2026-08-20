import json

# Define cross sections for Run 2
xsec_ttbb_fh_run2 = 19.902  # tt+bb fully hadronic 4FS xsec at 13 TeV (Run 2) - to be filled
xsec_ttbar_fh_run2 = 377.9  # ttbar fully hadronic cross section Run 2 - to be filled

# Read TTto4Q cross section from JSON file for Run 3
with open('datasets/datasets_definitions_TTto4Q_Run3.json', 'r') as f:
    data = json.load(f)

# Get the first entry's cross section
first_dataset = list(data.keys())[0]
xsec_ttbar_fh_run3 = data[first_dataset]['files'][0]['metadata']['xsec']

# Compute the final cross section
xsec_approx = xsec_ttbb_fh_run2 * xsec_ttbar_fh_run3 / xsec_ttbar_fh_run2

# Print all values
print(f"tt+bb fully hadronic 4FS xsec Run 2: {xsec_ttbb_fh_run2} pb")
print(f"ttbar fully hadronic xsec Run 2: {xsec_ttbar_fh_run2} pb")
print(f"ttbar fully hadronic xsec Run 3: {xsec_ttbar_fh_run3} pb")
print(f"Ratio Run 3 / Run 2: {xsec_ttbar_fh_run3 / xsec_ttbar_fh_run2}")
print(f"Final approximated tt+bb fully hadronic 4FS xsec Run 3: {xsec_approx} pb")