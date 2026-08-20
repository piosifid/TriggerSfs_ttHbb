#!/usr/bin/env python3
"""
Script to extract triggers matching a given prefix for Run 3 data-taking periods from ROOT files.
This script reads one data file and one MC file for each period and extracts
all HLT trigger paths starting with the specified prefix.
"""

import json
import uproot
import yaml
from collections import defaultdict
import argparse
import sys
import os

def load_datasets(data_file, mc_file):
    """Load dataset files and return their contents."""
    with open(data_file, 'r') as f:
        data_datasets = json.load(f)
    
    with open(mc_file, 'r') as f:
        mc_datasets = json.load(f)
    
    return data_datasets, mc_datasets

def get_first_file_for_period(datasets, year_period):
    """Get the first file for a given year period."""
    for dataset_name, dataset_info in datasets.items():
        if dataset_info['metadata']['year'] == year_period:
            if dataset_info['files']:
                return dataset_info['files'][0]
    return None

def extract_hlt_triggers(root_file_path, prefix='HLT_PFHT'):
    """Extract HLT trigger paths starting with the specified prefix from a ROOT file."""
    print(f"Opening file: {root_file_path}")
    with uproot.open(root_file_path) as f:
        # Get the Events tree
        tree = f['Events']
        
        # Get all branch names that start with the specified prefix
        all_branches = tree.keys()
        hlt_branches = [branch for branch in all_branches if branch.startswith(prefix)]
        
        # Separate BTag and other triggers
        btag_triggers = []
        other_triggers = []
        
        for branch in hlt_branches:
            # Remove 'HLT_' prefix
            trigger_name = branch.replace('HLT_', '')
            # Remove any trailing type information (like '/B', '/I', etc.)
            if '/' in trigger_name:
                trigger_name = trigger_name.split('/')[0]
            
            # Categorize triggers
            if 'BTag' in trigger_name and trigger_name not in btag_triggers:
                btag_triggers.append(trigger_name)
            elif trigger_name not in other_triggers:
                other_triggers.append(trigger_name)
        
        return {
            'btag': sorted(btag_triggers),
            'other': sorted(other_triggers)
        }

def main():
    parser = argparse.ArgumentParser(description='Extract triggers for Run 3')
    parser.add_argument('--data-file', required=True, help='Path to DATA_JetMET.json')
    parser.add_argument('--mc-file', required=True, help='Path to MC_QCD_run3.json')
    #parser.add_argument('--output-btag', default='triggers_BTag_run3.yaml', help='Output YAML file for BTag triggers')
    parser.add_argument('--output-yaml', default='triggers_run3.yaml', help='Output YAML file with all triggers')
    parser.add_argument('--use-mc-only', action='store_true', help='Use only MC files (skip data files)')
    
    args = parser.parse_args()
    
    # Load datasets
    print("Loading dataset files...")
    data_datasets, mc_datasets = load_datasets(args.data_file, args.mc_file)
    
    # Define the periods to process
    periods = ['2022_preEE', '2022_postEE', '2023_preBPix', '2023_postBPix', '2024']

    # HLT trigger prefix to look for
    trigger_prefix = 'HLT_PFHT'
    
    # Dictionary to store triggers for each period
    all_triggers = {}
    btag_triggers_all = {}
    
    for period in periods:
        print(f"\nProcessing period: {period}")
        
        btag_triggers_set = set()
        other_triggers_set = set()
        
        # Process data file for this period (unless using MC only)
        if not args.use_mc_only:
            data_file = get_first_file_for_period(data_datasets, period)
            if data_file:
                print(f"Processing DATA file for {period}")
                triggers_dict = extract_hlt_triggers(data_file, prefix=trigger_prefix)
                btag_triggers_set.update(triggers_dict['btag'])
                other_triggers_set.update(triggers_dict['other'])
                print(f"Found {len(triggers_dict['btag'])} BTag, {len(triggers_dict['other'])} other triggers in DATA")
            else:
                print(f"Warning: No DATA file found for period {period}")
        
        # Process MC file for this period
        mc_file = get_first_file_for_period(mc_datasets, period)
        if mc_file:
            print(f"Processing MC file for {period}")
            triggers_dict = extract_hlt_triggers(mc_file, prefix=trigger_prefix)
            btag_triggers_set.update(triggers_dict['btag'])
            other_triggers_set.update(triggers_dict['other'])
            print(f"Found {len(triggers_dict['btag'])} BTag, {len(triggers_dict['other'])} other triggers in MC")
        else:
            print(f"Warning: No MC file found for period {period}")
        
        # Store unique triggers for this period
        all_triggers_for_period = sorted(list(btag_triggers_set | other_triggers_set))
        
        if all_triggers_for_period:
            all_triggers[period] = {
                trigger_prefix: all_triggers_for_period
            }
            print(f"Total unique {trigger_prefix} triggers for {period}: {len(all_triggers_for_period)}")
        else:
            print(f"No {trigger_prefix} triggers found for period {period}")
        
        # Store BTag and other triggers separately
        if btag_triggers_set:
            btag_triggers_all[period] = {
                trigger_prefix: sorted(list(btag_triggers_set))
            }
            
    # Create the output structures
    output_structure_all = {
        'HLT_triggers': all_triggers
    }
    
    output_structure_ak4 = {
        'HLT_triggers': btag_triggers_all
    }
    
    # Write to YAML file (all triggers)
    print(f"\nWriting all triggers to {args.output_yaml}")
    with open(args.output_yaml, 'w') as f:
        yaml.dump(output_structure_all, f, default_flow_style=False, sort_keys=False)
    
    print("Done!")
    
    # Print summary
    print("\nSummary:")
    print("\nBTag Triggers:")
    for period, triggers in btag_triggers_all.items():
        print(f"  {period}: {len(triggers[trigger_prefix])} triggers")
        for trigger in triggers[trigger_prefix]:
            print(f"    - {trigger}")
    
    print("\nAll Triggers (combined):")
    for period, triggers in all_triggers.items():
        print(f"  {period}: {len(triggers[trigger_prefix])} triggers")

if __name__ == "__main__":
    main()
