#!/usr/bin/env python3
"""
Script to validate correctionlib JSON files in a directory.
Checks for file existence, valid JSON structure, and correctionlib compatibility.
"""

import os
import json
import sys
from pathlib import Path
from typing import Dict, List, Tuple
import correctionlib

def check_json_file(filepath: str) -> Tuple[str, str, str]:
    """
    Check if a JSON file is valid and can be loaded by correctionlib.
    
    Args:
        filepath: Path to the JSON file
        
    Returns:
        Tuple of (status, error_type, error_message)
        status: 'OK', 'WARNING', or 'ERROR'
        error_type: Type of error encountered
        error_message: Detailed error message
    """
    filename = os.path.basename(filepath)
    
    # Check 1: File exists
    if not os.path.exists(filepath):
        return 'ERROR', 'FILE_NOT_FOUND', f'File does not exist'
    
    # Check 2: File is not empty
    file_size = os.path.getsize(filepath)
    if file_size == 0:
        return 'ERROR', 'EMPTY_FILE', f'File is empty (0 bytes)'
    
    # Check 3: Valid JSON
    try:
        with open(filepath, 'r', encoding='utf-8') as f:
            data = json.load(f)
    except json.JSONDecodeError as e:
        return 'ERROR', 'INVALID_JSON', f'JSON decode error: {str(e)}'
    except UnicodeDecodeError as e:
        return 'ERROR', 'ENCODING_ERROR', f'File encoding error: {str(e)}'
    except Exception as e:
        return 'ERROR', 'READ_ERROR', f'Error reading file: {str(e)}'
    
    # Check 4: Can be loaded by correctionlib
    try:
        cset = correctionlib.CorrectionSet.from_file(filepath)
        num_corrections = len(cset.keys())
        return 'OK', 'VALID', f'Successfully loaded ({num_corrections} corrections)'
    except RuntimeError as e:
        error_msg = str(e)
        if 'Invalid Content node type' in error_msg:
            return 'ERROR', 'INVALID_SCHEMA', f'Invalid correctionlib schema: {error_msg}'
        else:
            return 'ERROR', 'CORRECTIONLIB_ERROR', f'CorrectionLib error: {error_msg}'
    except Exception as e:
        return 'ERROR', 'UNKNOWN_ERROR', f'Unexpected error: {str(e)}'

def scan_directory(directory: str, recursive: bool = False) -> Dict[str, List[Dict]]:
    """
    Scan directory for JSON files and validate them.
    
    Args:
        directory: Path to directory to scan
        recursive: Whether to scan subdirectories recursively
        
    Returns:
        Dictionary with validation results
    """
    results = {
        'valid': [],
        'errors': [],
        'warnings': []
    }
    
    # Find all JSON files
    if recursive:
        json_files = list(Path(directory).rglob('*.json'))
    else:
        json_files = list(Path(directory).glob('*.json'))
    
    if not json_files:
        print(f"⚠️  No JSON files found in {directory}")
        return results
    
    print(f"Found {len(json_files)} JSON file(s) to check\n")
    print("-" * 80)
    
    # Check each file
    for json_file in sorted(json_files):
        filepath = str(json_file)
        relative_path = os.path.relpath(filepath, directory)
        
        status, error_type, message = check_json_file(filepath)
        
        file_info = {
            'path': relative_path,
            'full_path': filepath,
            'size': os.path.getsize(filepath) if os.path.exists(filepath) else 0,
            'error_type': error_type,
            'message': message
        }
        
        # Print status
        if status == 'OK':
            print(f"✓ {relative_path}")
            print(f"  {message}")
            results['valid'].append(file_info)
        elif status == 'WARNING':
            print(f"⚠ {relative_path}")
            print(f"  {message}")
            results['warnings'].append(file_info)
        else:  # ERROR
            print(f"✗ {relative_path}")
            print(f"  {message}")
            results['errors'].append(file_info)
        
        print()
    
    return results

def print_report(results: Dict[str, List[Dict]]):
    """Print summary report of validation results."""
    total = len(results['valid']) + len(results['errors']) + len(results['warnings'])
    
    print("=" * 80)
    print("VALIDATION REPORT")
    print("=" * 80)
    print(f"Total files checked: {total}")
    print(f"✓ Valid files:       {len(results['valid'])} ({len(results['valid'])/total*100:.1f}%)" if total > 0 else "✓ Valid files:       0")
    print(f"✗ Corrupt files:     {len(results['errors'])} ({len(results['errors'])/total*100:.1f}%)" if total > 0 else "✗ Corrupt files:     0")
    print(f"⚠ Warnings:          {len(results['warnings'])} ({len(results['warnings'])/total*100:.1f}%)" if total > 0 else "⚠ Warnings:          0")
    print()
    
    # Error breakdown
    if results['errors']:
        print("ERROR BREAKDOWN:")
        error_types = {}
        for err in results['errors']:
            error_type = err['error_type']
            error_types[error_type] = error_types.get(error_type, 0) + 1
        
        for error_type, count in sorted(error_types.items(), key=lambda x: x[1], reverse=True):
            print(f"  {error_type}: {count}")
        print()
        
        print("CORRUPT FILES:")
        for err in results['errors']:
            print(f"  - {err['path']}")
            print(f"    Error: {err['message']}")
        print()

def main():
    """Main function."""
    import argparse
    
    parser = argparse.ArgumentParser(
        description='Validate correctionlib JSON files in a directory',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Examples:
  python validate_correctionlib.py /path/to/json/files
  python validate_correctionlib.py /path/to/json/files --recursive
  python validate_correctionlib.py . -r --verbose
        '''
    )
    parser.add_argument('directory', help='Directory containing JSON files')
    parser.add_argument('-r', '--recursive', action='store_true',
                        help='Scan subdirectories recursively')
    parser.add_argument('-v', '--verbose', action='store_true',
                        help='Verbose output')
    
    args = parser.parse_args()
    
    # Check if directory exists
    if not os.path.isdir(args.directory):
        print(f"Error: Directory '{args.directory}' does not exist")
        sys.exit(1)
    
    print(f"Scanning directory: {args.directory}")
    print(f"Recursive: {args.recursive}")
    print(f"CorrectionLib version: {correctionlib.__version__}")
    print()
    
    # Scan and validate
    results = scan_directory(args.directory, args.recursive)
    
    # Print report
    print_report(results)
    
    # Exit with error code if there are corrupt files
    if results['errors']:
        sys.exit(1)
    else:
        sys.exit(0)

if __name__ == '__main__':
    main()
