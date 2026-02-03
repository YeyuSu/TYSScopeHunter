"""
Functions for checking residue environment (e.g., positive charge environment for TYS/UNK)
"""

import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
from typing import Tuple, List


def check_residue_positive_charge_environment(
    structure_file: str,
    residue_name: str = 'TYS',
    target_chain: str = 'A',
    binder_chain: str = 'B',
    distance_cutoff: float = 6.0,
    min_total: int = 3,
    min_arg: int = 1,
    min_lys: int = 2,
    max_lys: int = None
) -> Tuple[bool, str]:
    """
    Check if specified residue (TYS/UNK) has proper positive charge environment.
    
    Requirements: Within distance_cutoff, at least min_total R/K from binder_chain,
    with at least min_arg R and min_lys K. If max_lys is set, K count must be < max_lys.
    
    Args:
        structure_file: Path to PDB or CIF file
        residue_name: Name of residue to check (TYS, UNK, etc.)
        target_chain: Chain ID containing the residue (default: 'A')
        binder_chain: Chain ID containing R/K residues (default: 'B')
        distance_cutoff: Distance cutoff in Angstroms (default: 6.0)
        min_total: Minimum total R+K count (default: 3)
        min_arg: Minimum ARG count (default: 1)
        min_lys: Minimum LYS count (default: 2)
        max_lys: Maximum LYS count, None means no limit (default: None)
    
    Returns:
        Tuple of (bool: passed, str: message)
    """
    # Load structure
    if structure_file.endswith('.cif'):
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)
    
    try:
        structure = parser.get_structure('complex', structure_file)
    except Exception as e:
        return False, f"Failed to parse structure: {e}"
    
    # Find target residues (TYS/UNK) in target chain
    target_residues = []
    target_chain_obj = None
    binder_chain_obj = None
    
    for chain in structure[0]:
        if chain.id == target_chain:
            target_chain_obj = chain
            for residue in chain:
                # Only match exact residue name, or TYR if residue_name is TYS
                if residue.get_resname() == residue_name:
                    target_residues.append(residue)
                elif residue_name == 'TYS' and residue.get_resname() == 'TYR':
                    # For TYS, also check TYR (converted TYS)
                    target_residues.append(residue)
        elif chain.id == binder_chain:
            binder_chain_obj = chain
    
    if not target_residues:
        return False, f"No {residue_name} found in chain {target_chain}"
    
    if not binder_chain_obj:
        return False, f"Chain {binder_chain} not found"
    
    # Check each target residue
    for target_res in target_residues:
        target_atoms = [atom for atom in target_res.get_atoms()]
        target_coords = np.array([atom.coord for atom in target_atoms])
        
        # Find R and K residues in binder chain
        r_count = 0
        k_count = 0
        
        for residue in binder_chain_obj:
            if residue.get_resname() in ['ARG', 'LYS']:
                res_atoms = [atom for atom in residue.get_atoms()]
                res_coords = np.array([atom.coord for atom in res_atoms])
                
                # Calculate minimum distance
                distances = np.linalg.norm(
                    target_coords[:, np.newaxis] - res_coords, axis=2
                )
                min_dist = np.min(distances)
                
                if min_dist <= distance_cutoff:
                    if residue.get_resname() == 'ARG':
                        r_count += 1
                    elif residue.get_resname() == 'LYS':
                        k_count += 1
        
        total_positive = r_count + k_count
        
        # Check requirements
        passed = total_positive >= min_total
        
        # Apply additional constraints only if specified
        if min_arg > 0:
            passed = passed and (r_count >= min_arg)
        if min_lys > 0:
            passed = passed and (k_count >= min_lys)
        if max_lys is not None:
            passed = passed and (k_count < max_lys)
        
        if passed:
            return True, f"{residue_name} environment OK: {r_count}R + {k_count}K (total={total_positive})"
        else:
            # Build requirements string
            req_parts = []
            req_parts.append(f"total>={min_total} R+K")
            if min_arg > 0:
                req_parts.append(f">={min_arg}R")
            if min_lys > 0:
                req_parts.append(f">={min_lys}K")
            if max_lys is not None:
                req_parts.append(f"K<{max_lys}")
            requirements = ", ".join(req_parts)
            return False, f"{residue_name} environment failed: {r_count}R + {k_count}K (total={total_positive}, need {requirements})"
    
    return False, f"No valid {residue_name} environment found"

