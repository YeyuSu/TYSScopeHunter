#!/usr/bin/env python3
"""
Quick test script to process a single binder folder
Useful for debugging and testing the pipeline
"""

import sys
import os
import json
from pathlib import Path

# Add current directory to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from bindcraft_filter import process_single_binder

def test_single_binder(binder_folder: str, filters_path: str = None):
    """Test processing a single binder folder"""
    
    # Load filters
    if filters_path and os.path.exists(filters_path):
        with open(filters_path, 'r') as f:
            filters = json.load(f)
    else:
        # Use minimal filters for testing
        filters = {
            "Average_pLDDT": {"threshold": 0.8, "higher": True},
            "Average_dG": {"threshold": 0, "higher": False},
        }
    
    # Check if folder exists
    if not os.path.exists(binder_folder):
        print(f"Error: Folder not found: {binder_folder}")
        return None
    
    # Check for sample folders
    sample_folders = [
        d for d in os.listdir(binder_folder)
        if d.startswith('seed-1_sample-') and 
        os.path.isdir(os.path.join(binder_folder, d))
    ]
    
    print(f"Found {len(sample_folders)} sample folders")
    if len(sample_folders) != 5:
        print(f"Warning: Expected 5 samples, found {len(sample_folders)}")
    
    # Process the binder
    print(f"\nProcessing: {os.path.basename(binder_folder)}")
    print("=" * 60)
    
    try:
        result = process_single_binder((binder_folder, filters, 'dssp'))
        
        if result:
            print("\n" + "=" * 60)
            print("Results:")
            print("=" * 60)
            
            # Print key results
            key_metrics = [
                'Binder_Name',
                'Pass_All_Filters',
                'Pass_Filters',
                'Pass_Custom_Filters',
                'TYS_Positive_Charge_OK',
                'TYS_Environment',
                'Sample_RMSD',
                'Interface_SASA',
                'Average_dG',
                'Average_ShapeComplementarity',
                'Average_n_InterfaceResidues',
                'Average_n_InterfaceHbonds',
                'Unmet_Filters',
                'Custom_Filter_Notes'
            ]
            
            for metric in key_metrics:
                if metric in result:
                    value = result[metric]
                    print(f"  {metric:40s}: {value}")
            
            print("\n" + "=" * 60)
            
            if result['Pass_All_Filters']:
                print("✓ PASSED all filters!")
            else:
                print("✗ FAILED filters")
                if result.get('Unmet_Filters') != 'None':
                    print(f"  BindCraft filters failed: {result['Unmet_Filters']}")
                if result.get('Custom_Filter_Notes') != 'None':
                    print(f"  Custom filters failed: {result['Custom_Filter_Notes']}")
            
            print("=" * 60)
            
            return result
        else:
            print("Error: Processing returned None")
            return None
            
    except Exception as e:
        print(f"\nError during processing: {e}")
        import traceback
        traceback.print_exc()
        return None


if __name__ == '__main__':
    import argparse
    
    parser = argparse.ArgumentParser(description='Test TYSScopeHunter filter on a single binder')
    parser.add_argument('binder_folder', type=str,
                       help='Path to binder folder')
    parser.add_argument('--filters', '-f', type=str, default=None,
                       help='Path to filters JSON file')
    
    args = parser.parse_args()
    
    # Initialize PyRosetta if available
    try:
        import pyrosetta as pr
        print("Initializing PyRosetta...")
        pr.init('-ignore_unrecognized_res -ignore_zero_occupancy -mute all')
        print("PyRosetta initialized successfully")
    except ImportError:
        print("PyRosetta not available - will skip PyRosetta-based metrics")
    
    # Run test
    result = test_single_binder(args.binder_folder, args.filters)
    
    if result:
        sys.exit(0)
    else:
        sys.exit(1)


