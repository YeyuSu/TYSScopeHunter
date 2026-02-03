#!/usr/bin/env python3
"""
Skeleton Filter - Quick screening for non-natural residue environment

This script performs fast screening of PDB/CIF files to check if non-natural
residues (e.g., UNK, TYS) have proper positive charge environment without
requiring AF3 prediction results or PyRosetta calculations.

Usage:
    python skeleton_filter.py -i thrombin_designs/ --residue-name UNK
"""

import os
import sys
import argparse
from pathlib import Path
from typing import List, Tuple
import pandas as pd

# Add utils to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from utils.residue_environment import check_residue_positive_charge_environment


def find_structure_files(input_dir: str) -> List[str]:
    """
    Find all PDB and CIF files in the input directory.
    
    Args:
        input_dir: Directory containing structure files
    
    Returns:
        List of file paths (unique)
    """
    input_path = Path(input_dir)
    if not input_path.exists():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")
    
    structure_files = set()  # Use set to avoid duplicates
    for ext in ['.pdb', '.cif']:
        # Search in current directory
        structure_files.update(input_path.glob(f'*{ext}'))
        # Search in subdirectories (if any)
        structure_files.update(input_path.glob(f'**/*{ext}'))
    
    # Convert to sorted list of absolute paths
    return sorted([str(f.resolve()) for f in structure_files])


def process_single_structure(
    structure_file: str,
    residue_name: str = 'UNK',
    target_chain: str = 'A',
    binder_chain: str = 'B',
    distance_cutoff: float = 5.0
) -> dict:
    """
    Process a single structure file.
    
    Args:
        structure_file: Path to structure file
        residue_name: Name of non-natural residue to check
        target_chain: Chain ID containing the residue
        binder_chain: Chain ID containing R/K residues
        distance_cutoff: Distance cutoff in Angstroms
    
    Returns:
        Dictionary with results
    """
    file_name = Path(structure_file).name
    
    # Check residue environment
    # Requirements: R+K >= 3 (only check total count, no restrictions on R/K ratio)
    passed, message = check_residue_positive_charge_environment(
        structure_file=structure_file,
        residue_name=residue_name,
        target_chain=target_chain,
        binder_chain=binder_chain,
        distance_cutoff=distance_cutoff,
        min_total=3,
        min_arg=0,  # No minimum R requirement
        min_lys=0,  # No minimum K requirement
        max_lys=None  # No maximum K limit
    )
    
    return {
        'File_Name': file_name,
        'File_Path': structure_file,
        'Residue_Name': residue_name,
        'Passed': passed,
        'Message': message
    }


def main():
    parser = argparse.ArgumentParser(
        description='Skeleton Filter - Quick screening for non-natural residue environment',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic usage with UNK residue
  python skeleton_filter.py -i thrombin_designs/ --residue-name UNK
  
  # Check TYS residue with custom distance
  python skeleton_filter.py -i designs/ --residue-name TYS --distance 6.0
  
  # Custom chain IDs
  python skeleton_filter.py -i designs/ --target-chain A --binder-chain B
        """
    )
    
    parser.add_argument(
        '--input_dir', '-i',
        type=str,
        required=True,
        help='Directory containing PDB/CIF files'
    )
    
    parser.add_argument(
        '--output', '-o',
        type=str,
        default='skeleton_filter_results.csv',
        help='Output CSV file name (default: skeleton_filter_results.csv)'
    )
    
    parser.add_argument(
        '--residue-name',
        type=str,
        default='UNK',
        help='Name of non-natural residue to check (default: UNK, can be TYS, etc.)'
    )
    
    parser.add_argument(
        '--target-chain',
        type=str,
        default='A',
        help='Chain ID containing the non-natural residue (default: A)'
    )
    
    parser.add_argument(
        '--binder-chain',
        type=str,
        default='B',
        help='Chain ID containing R/K residues (default: B)'
    )
    
    parser.add_argument(
        '--distance',
        type=float,
        default=6.0,
        help='Distance cutoff in Angstroms (default: 6.0)'
    )
    
    parser.add_argument(
        '--processes', '-p',
        type=int,
        default=1,
        help='Number of parallel processes (default: 1, single-threaded for now)'
    )
    
    args = parser.parse_args()
    
    # Find all structure files
    print("="*70)
    print("Skeleton Filter - Quick Residue Environment Screening")
    print("="*70)
    print(f"\nInput directory: {args.input_dir}")
    print(f"Residue name: {args.residue_name}")
    print(f"Target chain: {args.target_chain}")
    print(f"Binder chain: {args.binder_chain}")
    print(f"Distance cutoff: {args.distance} Angstrom")
    print(f"\nSearching for structure files...")
    
    try:
        structure_files = find_structure_files(args.input_dir)
    except FileNotFoundError as e:
        print(f"Error: {e}")
        sys.exit(1)
    
    if not structure_files:
        print(f"Error: No PDB or CIF files found in {args.input_dir}")
        sys.exit(1)
    
    print(f"Found {len(structure_files)} structure files")
    print("="*70)
    print("Processing structures...")
    print("="*70)
    
    # Process each file
    results = []
    for i, structure_file in enumerate(structure_files, 1):
        file_name = Path(structure_file).name
        print(f"[{i}/{len(structure_files)}] Processing: {file_name}")
        
        try:
            result = process_single_structure(
                structure_file=structure_file,
                residue_name=args.residue_name,
                target_chain=args.target_chain,
                binder_chain=args.binder_chain,
                distance_cutoff=args.distance
            )
            results.append(result)
            
            # Print result
            status = "[PASSED]" if result['Passed'] else "[FAILED]"
            print(f"  {status}: {result['Message']}")
            
        except Exception as e:
            print(f"  [ERROR]: {e}")
            results.append({
                'File_Name': file_name,
                'File_Path': structure_file,
                'Residue_Name': args.residue_name,
                'Passed': False,
                'Message': f"Error: {str(e)}"
            })
    
    # Save results
    if results:
        df = pd.DataFrame(results)
        
        # Reorder columns
        priority_cols = ['File_Name', 'Passed', 'Message', 'Residue_Name']
        other_cols = [c for c in df.columns if c not in priority_cols]
        df = df[priority_cols + other_cols]
        
        df.to_csv(args.output, index=False)
        
        # Print summary
        print("\n" + "="*70)
        print("Summary")
        print("="*70)
        total = len(results)
        passed = sum(1 for r in results if r['Passed'])
        failed = total - passed
        
        print(f"\nTotal processed: {total}")
        print(f"Passed: {passed} ({passed/total*100:.1f}%)")
        print(f"Failed: {failed} ({failed/total*100:.1f}%)")
        print(f"\nResults saved to: {args.output}")
        
        # Save passed file list
        if passed > 0:
            passed_files = [r['File_Name'] for r in results if r['Passed']]
            passed_file = args.output.replace('.csv', '_passed.txt')
            with open(passed_file, 'w') as f:
                for file_name in passed_files:
                    f.write(f"{file_name}\n")
            print(f"Passed file list saved to: {passed_file}")
        
        print("="*70)
    else:
        print("\nNo results to save")


if __name__ == '__main__':
    main()

