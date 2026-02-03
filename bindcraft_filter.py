#!/usr/bin/env python3
"""
TYSScopeHunter - Binder Filter Script for Pre-generated Binder Structures
Adapted to filter existing binder designs with CIF format and non-standard amino acid TYS
"""

import os
import sys
import json
import shutil
import warnings
import argparse
import tempfile
from pathlib import Path
from multiprocessing import Pool, cpu_count, Manager
from typing import Dict, List, Tuple, Optional

import numpy as np
import pandas as pd
from Bio import BiopythonWarning
from Bio.PDB import MMCIFIO, MMCIFParser, PDBParser, PDBIO, Superimposer, DSSP, Selection
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial import cKDTree
from collections import defaultdict

# Suppress warnings
warnings.simplefilter(action='ignore', category=FutureWarning)
warnings.simplefilter(action='ignore', category=DeprecationWarning)
warnings.simplefilter(action='ignore', category=BiopythonWarning)

# Try to import PyRosetta
try:
    import pyrosetta as pr
    from pyrosetta.rosetta.core.kinematics import MoveMap
    from pyrosetta.rosetta.core.select.residue_selector import ChainSelector
    from pyrosetta.rosetta.protocols.simple_moves import AlignChainMover
    from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
    from pyrosetta.rosetta.protocols.relax import FastRelax
    from pyrosetta.rosetta.protocols.rosetta_scripts import XmlObjects
    PYROSETTA_AVAILABLE = True
except ImportError:
    PYROSETTA_AVAILABLE = False
    print("WARNING: PyRosetta not available. Will skip PyRosetta-based metrics.")


# ============================================================================
# Utility Functions
# ============================================================================

def check_iptm_threshold(binder_folder: str, iptm_threshold: float) -> Tuple[bool, float]:
    """
    检查binder的summary_confidences.json中的iptm值
    返回: (是否通过阈值, iptm值)
    """
    # 查找summary_confidences.json文件
    json_files = [f for f in os.listdir(binder_folder) 
                  if f.endswith('_summary_confidences.json')]
    
    if not json_files:
        return False, None
    
    json_file = os.path.join(binder_folder, json_files[0])
    
    try:
        with open(json_file, 'r') as f:
            data = json.load(f)
        
        # 获取iptm值
        iptm = data.get('iptm', None)
        
        if iptm is None:
            return False, None
        
        # 检查是否大于阈值
        if iptm > iptm_threshold:
            return True, iptm
        else:
            return False, iptm
    
    except Exception as e:
        print(f"Warning: Failed to read {json_file}: {e}")
        return False, None


def convert_tys_to_tyr_in_pdb(pdb_file: str) -> str:
    """Convert TYS residues to TYR in PDB file for PyRosetta compatibility"""
    with open(pdb_file, 'r') as f:
        lines = f.readlines()
    
    modified_lines = []
    for line in lines:
        if line.startswith(('ATOM', 'HETATM')):
            if 'TYS' in line:
                # Replace TYS with TYR (keeping position)
                line = line.replace('TYS', 'TYR')
        modified_lines.append(line)
    
    # Write to temporary file
    temp_pdb = pdb_file.replace('.pdb', '_tyr.pdb')
    with open(temp_pdb, 'w') as f:
        f.writelines(modified_lines)
    
    return temp_pdb


def cif_to_pdb(cif_file: str, output_pdb: str) -> str:
    """Convert CIF file to PDB format"""
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure('structure', cif_file)
    
    io = PDBIO()
    io.set_structure(structure)
    io.save(output_pdb)
    
    return output_pdb


def clean_pdb(pdb_file: str):
    """Clean unnecessary information from PDB file"""
    with open(pdb_file, 'r') as f_in:
        relevant_lines = [line for line in f_in if line.startswith(('ATOM', 'HETATM', 'MODEL', 'TER', 'END', 'LINK'))]
    
    with open(pdb_file, 'w') as f_out:
        f_out.writelines(relevant_lines)


def find_tys_residues(pdb_file: str, chain_id: str = 'B') -> List[int]:
    """Find TYS residue numbers in the structure"""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('complex', pdb_file)
    
    tys_residues = []
    for chain in structure[0]:
        if chain.id == chain_id:
            for residue in chain:
                if residue.get_resname() == 'TYS':
                    tys_residues.append(residue.id[1])
    
    return tys_residues


def check_tys_positive_charge_environment(pdb_file: str, distance_cutoff: float = 6.0) -> Tuple[bool, str]:
    """
    Check if TYS residues have proper positive charge environment
    Requirements: Within 6Å, at least 3 R/K from chain A (at least 1R + 2K, not 3K)
    
    Note: This function is kept for backward compatibility. The actual implementation
    is now in utils.residue_environment module.
    """
    # Try to use shared function if available
    try:
        from utils.residue_environment import check_residue_positive_charge_environment
        return check_residue_positive_charge_environment(
            structure_file=pdb_file,
            residue_name='TYS',
            target_chain='B',  # TYS is in binder chain
            binder_chain='A',  # R/K are in target chain
            distance_cutoff=distance_cutoff,
            min_total=3,
            min_arg=1,
            min_lys=2,
            max_lys=3
        )
    except ImportError:
        # Fallback to original implementation if utils not available
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('complex', pdb_file)
        
        # Find TYS residues in chain B
        tys_residues = []
        chain_b = None
        chain_a = None
        
        for chain in structure[0]:
            if chain.id == 'B':
                chain_b = chain
                for residue in chain:
                    if residue.get_resname() in ['TYS', 'TYR']:  # Include TYR as converted TYS
                        tys_residues.append(residue)
            elif chain.id == 'A':
                chain_a = chain
        
        if not tys_residues or not chain_a:
            return False, "No TYS found or chain A missing"
        
        # Check each TYS
        for tys_res in tys_residues:
            tys_atoms = [atom for atom in tys_res.get_atoms()]
            tys_coords = np.array([atom.coord for atom in tys_atoms])
            
            # Find R and K residues in chain A
            r_count = 0
            k_count = 0
            
            for residue in chain_a:
                if residue.get_resname() in ['ARG', 'LYS']:
                    res_atoms = [atom for atom in residue.get_atoms()]
                    res_coords = np.array([atom.coord for atom in res_atoms])
                    
                    # Calculate minimum distance
                    distances = np.linalg.norm(tys_coords[:, np.newaxis] - res_coords, axis=2)
                    min_dist = np.min(distances)
                    
                    if min_dist <= distance_cutoff:
                        if residue.get_resname() == 'ARG':
                            r_count += 1
                        elif residue.get_resname() == 'LYS':
                            k_count += 1
            
            total_positive = r_count + k_count
            
            # Check requirements: at least 3 total, at least 1 R, at least 2 K, not 3 K
            if total_positive >= 3 and r_count >= 1 and k_count >= 2 and k_count < 3:
                return True, f"TYS environment OK: {r_count}R + {k_count}K"
            else:
                return False, f"TYS environment failed: {r_count}R + {k_count}K (need ≥1R + ≥2K, total≥3, K<3)"
        
        return False, "No valid TYS environment found"


def calculate_sample_rmsd(pdb_files: List[str], chain_id: str = 'B') -> float:
    """Calculate average RMSD between all sample pairs for specified chain"""
    parser = PDBParser(QUIET=True)
    structures = [parser.get_structure(f'struct_{i}', pdb) for i, pdb in enumerate(pdb_files)]
    
    # Extract CA atoms from specified chain
    ca_atoms_list = []
    for structure in structures:
        ca_atoms = []
        for chain in structure[0]:
            if chain.id == chain_id:
                for residue in chain:
                    if 'CA' in residue:
                        ca_atoms.append(residue['CA'])
        ca_atoms_list.append(ca_atoms)
    
    # Calculate pairwise RMSDs
    rmsds = []
    sup = Superimposer()
    
    for i in range(len(ca_atoms_list)):
        for j in range(i + 1, len(ca_atoms_list)):
            try:
                sup.set_atoms(ca_atoms_list[i], ca_atoms_list[j])
                rmsds.append(sup.rms)
            except Exception as e:
                print(f"Warning: RMSD calculation failed: {e}")
                continue
    
    if rmsds:
        return round(np.mean(rmsds), 2)
    else:
        return 999.0  # Return high value if calculation fails


def calculate_interface_sasa(pdb_file: str) -> float:
    """Calculate interface SASA (buried surface area upon binding)"""
    if not PYROSETTA_AVAILABLE:
        return None
    
    try:
        pose = pr.pose_from_pdb(pdb_file)
        
        # Calculate interface analyzer
        iam = InterfaceAnalyzerMover()
        iam.set_interface("A_B")
        iam.set_calc_dSASA(True)
        iam.apply(pose)
        
        interface_dSASA = iam.get_interface_delta_sasa()
        return round(interface_dSASA, 2)
    except Exception as e:
        print(f"Warning: Interface SASA calculation failed: {e}")
        return None


# ============================================================================
# BioPython-based Analysis Functions
# ============================================================================

three_to_one_map = {
    'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E', 'PHE': 'F',
    'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LYS': 'K', 'LEU': 'L',
    'MET': 'M', 'ASN': 'N', 'PRO': 'P', 'GLN': 'Q', 'ARG': 'R',
    'SER': 'S', 'THR': 'T', 'VAL': 'V', 'TRP': 'W', 'TYR': 'Y',
    'TYS': 'Y'  # Map TYS to Y for analysis
}


def calculate_clash_score(pdb_file: str, threshold: float = 2.4, only_ca: bool = False) -> int:
    """Detect atomic clashes"""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('protein', pdb_file)
    
    atoms = []
    atom_info = []
    
    for model in structure:
        for chain in model:
            for residue in chain:
                for atom in residue:
                    if atom.element == 'H':
                        continue
                    if only_ca and atom.get_name() != 'CA':
                        continue
                    atoms.append(atom.coord)
                    atom_info.append((chain.id, residue.id[1], atom.get_name(), atom.coord))
    
    tree = cKDTree(atoms)
    pairs = tree.query_pairs(threshold)
    
    valid_pairs = set()
    for (i, j) in pairs:
        chain_i, res_i, name_i, coord_i = atom_info[i]
        chain_j, res_j, name_j, coord_j = atom_info[j]
        
        if chain_i == chain_j and res_i == res_j:
            continue
        if chain_i == chain_j and abs(res_i - res_j) == 1:
            continue
        if not only_ca and chain_i == chain_j:
            continue
        
        valid_pairs.add((i, j))
    
    return len(valid_pairs)


def hotspot_residues(pdb_file: str, binder_chain: str = "B", atom_distance_cutoff: float = 4.0) -> Dict:
    """Identify interacting residues at the binder interface"""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("complex", pdb_file)
    
    binder_atoms = Selection.unfold_entities(structure[0][binder_chain], 'A')
    binder_coords = np.array([atom.coord for atom in binder_atoms])
    
    target_atoms = Selection.unfold_entities(structure[0]['A'], 'A')
    target_coords = np.array([atom.coord for atom in target_atoms])
    
    binder_tree = cKDTree(binder_coords)
    target_tree = cKDTree(target_coords)
    
    interacting_residues = {}
    pairs = binder_tree.query_ball_tree(target_tree, atom_distance_cutoff)
    
    for binder_idx, close_indices in enumerate(pairs):
        binder_residue = binder_atoms[binder_idx].get_parent()
        binder_resname = binder_residue.get_resname()
        
        if binder_resname in three_to_one_map:
            aa_single_letter = three_to_one_map[binder_resname]
            for close_idx in close_indices:
                target_residue = target_atoms[close_idx].get_parent()
                interacting_residues[binder_residue.id[1]] = aa_single_letter
    
    return interacting_residues


def calculate_percentages(total: int, helix: int, sheet: int) -> Tuple[float, float, float]:
    """Calculate secondary structure percentages"""
    helix_percentage = round((helix / total) * 100, 2) if total > 0 else 0
    sheet_percentage = round((sheet / total) * 100, 2) if total > 0 else 0
    loop_percentage = round(((total - helix - sheet) / total) * 100, 2) if total > 0 else 0
    return helix_percentage, sheet_percentage, loop_percentage


def calc_ss_percentage(pdb_file: str, dssp_path: str, chain_id: str = "B", 
                       atom_distance_cutoff: float = 4.0) -> Tuple:
    """Calculate secondary structure percentage of design"""
    # Skip if DSSP not available
    if not dssp_path or not os.path.exists(dssp_path):
        return (0, 0, 0, 0, 0, 0, 0, 0)
    
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('protein', pdb_file)
    model = structure[0]
    
    try:
        dssp = DSSP(model, pdb_file, dssp=dssp_path)
    except Exception as e:
        # Silently return zeros if DSSP fails
        return (0, 0, 0, 0, 0, 0, 0, 0)
    
    ss_counts = defaultdict(int)
    ss_interface_counts = defaultdict(int)
    plddts_interface = []
    plddts_ss = []
    
    chain = model[chain_id]
    interacting_residues = set(hotspot_residues(pdb_file, chain_id, atom_distance_cutoff).keys())
    
    for residue in chain:
        residue_id = residue.id[1]
        if (chain_id, residue_id) in dssp:
            ss = dssp[(chain_id, residue_id)][2]
            ss_type = 'loop'
            if ss in ['H', 'G', 'I']:
                ss_type = 'helix'
            elif ss == 'E':
                ss_type = 'sheet'
            
            ss_counts[ss_type] += 1
            
            if ss_type != 'loop':
                avg_plddt_ss = sum(atom.bfactor for atom in residue) / len(residue)
                plddts_ss.append(avg_plddt_ss)
            
            if residue_id in interacting_residues:
                ss_interface_counts[ss_type] += 1
                avg_plddt_residue = sum(atom.bfactor for atom in residue) / len(residue)
                plddts_interface.append(avg_plddt_residue)
    
    total_residues = sum(ss_counts.values())
    total_interface_residues = sum(ss_interface_counts.values())
    
    percentages = calculate_percentages(total_residues, ss_counts['helix'], ss_counts['sheet'])
    interface_percentages = calculate_percentages(total_interface_residues, 
                                                  ss_interface_counts['helix'], 
                                                  ss_interface_counts['sheet'])
    
    i_plddt = round(sum(plddts_interface) / len(plddts_interface) / 100, 2) if plddts_interface else 0
    ss_plddt = round(sum(plddts_ss) / len(plddts_ss) / 100, 2) if plddts_ss else 0
    
    return (*percentages, *interface_percentages, i_plddt, ss_plddt)


# ============================================================================
# PyRosetta-based Analysis Functions
# ============================================================================

def pr_relax(pdb_file: str, relaxed_pdb_path: str):
    """Relax structure using PyRosetta FastRelax"""
    if not PYROSETTA_AVAILABLE:
        # If PyRosetta not available, just copy the file
        shutil.copy(pdb_file, relaxed_pdb_path)
        return
    
    if os.path.exists(relaxed_pdb_path):
        return
    
    try:
        pose = pr.pose_from_pdb(pdb_file)
        start_pose = pose.clone()
        
        mmf = MoveMap()
        mmf.set_chi(True)
        mmf.set_bb(True)
        mmf.set_jump(False)
        
        fastrelax = FastRelax()
        scorefxn = pr.get_fa_scorefxn()
        fastrelax.set_scorefxn(scorefxn)
        fastrelax.set_movemap(mmf)
        fastrelax.max_iter(200)
        fastrelax.min_type("lbfgs_armijo_nonmonotone")
        fastrelax.constrain_relax_to_start_coords(True)
        fastrelax.apply(pose)
        
        align = AlignChainMover()
        align.source_chain(0)
        align.target_chain(0)
        align.pose(start_pose)
        align.apply(pose)
        
        for resid in range(1, pose.total_residue() + 1):
            if pose.residue(resid).is_protein():
                bfactor = start_pose.pdb_info().bfactor(resid, 1)
                for atom_id in range(1, pose.residue(resid).natoms() + 1):
                    pose.pdb_info().bfactor(resid, atom_id, bfactor)
        
        pose.dump_pdb(relaxed_pdb_path)
        clean_pdb(relaxed_pdb_path)
    except Exception as e:
        print(f"Warning: Relaxation failed: {e}, using original structure")
        shutil.copy(pdb_file, relaxed_pdb_path)


def score_interface(pdb_file: str, binder_chain: str = "B") -> Tuple[Dict, Dict, str]:
    """Calculate PyRosetta interface scores"""
    if not PYROSETTA_AVAILABLE:
        return {}, {}, ""
    
    try:
        pose = pr.pose_from_pdb(pdb_file)
        
        iam = InterfaceAnalyzerMover()
        iam.set_interface("A_B")
        scorefxn = pr.get_fa_scorefxn()
        iam.set_scorefunction(scorefxn)
        iam.set_compute_packstat(True)
        iam.set_compute_interface_energy(True)
        iam.set_calc_dSASA(True)
        iam.set_calc_hbond_sasaE(True)
        iam.set_compute_interface_sc(True)
        iam.set_pack_separated(True)
        iam.apply(pose)
        
        interface_AA = {aa: 0 for aa in 'ACDEFGHIKLMNPQRSTVWY'}
        interface_residues_set = hotspot_residues(pdb_file, binder_chain)
        interface_residues_pdb_ids = []
        
        for pdb_res_num, aa_type in interface_residues_set.items():
            interface_AA[aa_type] += 1
            interface_residues_pdb_ids.append(f"{binder_chain}{pdb_res_num}")
        
        interface_nres = len(interface_residues_pdb_ids)
        interface_residues_pdb_ids_str = ','.join(interface_residues_pdb_ids)
        
        hydrophobic_aa = set('ACFILMPVWY')
        hydrophobic_count = sum(interface_AA[aa] for aa in hydrophobic_aa)
        interface_hydrophobicity = (hydrophobic_count / interface_nres) * 100 if interface_nres != 0 else 0
        
        interfacescore = iam.get_all_data()
        interface_sc = interfacescore.sc_value
        interface_interface_hbonds = interfacescore.interface_hbonds
        interface_dG = iam.get_interface_dG()
        interface_dSASA = iam.get_interface_delta_sasa()
        interface_packstat = iam.get_interface_packstat()
        interface_dG_SASA_ratio = interfacescore.dG_dSASA_ratio * 100
        
        # Try to calculate buried unsaturated H-bonds (requires DAlphaBall)
        try:
            buns_filter = XmlObjects.static_get_filter(
                '<BuriedUnsatHbonds report_all_heavy_atom_unsats="true" scorefxn="scorefxn" '
                'ignore_surface_res="false" use_ddG_style="true" dalphaball_sasa="1" '
                'probe_radius="1.1" burial_cutoff_apo="0.2" confidence="0" />'
            )
            interface_delta_unsat_hbonds = buns_filter.report_sm(pose)
        except Exception as e:
            # If DAlphaBall not available, skip this metric
            interface_delta_unsat_hbonds = None
            if "dalphaball" in str(e).lower():
                pass  # Expected error, silently skip
            else:
                print(f"Warning: Buried unsaturated H-bonds calculation failed: {e}")
        
        if interface_nres != 0:
            interface_hbond_percentage = (interface_interface_hbonds / interface_nres) * 100
            if interface_delta_unsat_hbonds is not None:
                interface_bunsch_percentage = (interface_delta_unsat_hbonds / interface_nres) * 100
            else:
                interface_bunsch_percentage = None
        else:
            interface_hbond_percentage = None
            interface_bunsch_percentage = None
        
        chain_design = ChainSelector(binder_chain)
        tem = pr.rosetta.core.simple_metrics.metrics.TotalEnergyMetric()
        tem.set_scorefunction(scorefxn)
        tem.set_residue_selector(chain_design)
        binder_score = tem.calculate(pose)
        
        bsasa = pr.rosetta.core.simple_metrics.metrics.SasaMetric()
        bsasa.set_residue_selector(chain_design)
        binder_sasa = bsasa.calculate(pose)
        
        interface_binder_fraction = (interface_dSASA / binder_sasa) * 100 if binder_sasa > 0 else 0
        
        binder_pose = {pose.pdb_info().chain(pose.conformation().chain_begin(i)): p 
                      for i, p in zip(range(1, pose.num_chains()+1), pose.split_by_chain())}[binder_chain]
        
        layer_sel = pr.rosetta.core.select.residue_selector.LayerSelector()
        layer_sel.set_layers(pick_core=False, pick_boundary=False, pick_surface=True)
        surface_res = layer_sel.apply(binder_pose)
        
        exp_apol_count = 0
        total_count = 0
        
        for i in range(1, len(surface_res) + 1):
            if surface_res[i] == True:
                res = binder_pose.residue(i)
                if res.is_apolar() == True or res.name() in ['PHE', 'TRP', 'TYR']:
                    exp_apol_count += 1
                total_count += 1
        
        surface_hydrophobicity = exp_apol_count / total_count if total_count > 0 else 0
        
        interface_scores = {
            'binder_score': binder_score,
            'surface_hydrophobicity': surface_hydrophobicity,
            'interface_sc': interface_sc,
            'interface_packstat': interface_packstat,
            'interface_dG': interface_dG,
            'interface_dSASA': interface_dSASA,
            'interface_dG_SASA_ratio': interface_dG_SASA_ratio,
            'interface_fraction': interface_binder_fraction,
            'interface_hydrophobicity': interface_hydrophobicity,
            'interface_nres': interface_nres,
            'interface_interface_hbonds': interface_interface_hbonds,
            'interface_hbond_percentage': interface_hbond_percentage,
            'interface_delta_unsat_hbonds': interface_delta_unsat_hbonds,
            'interface_delta_unsat_hbonds_percentage': interface_bunsch_percentage
        }
        
        interface_scores = {k: round(v, 2) if isinstance(v, float) else v 
                          for k, v in interface_scores.items()}
        
        return interface_scores, interface_AA, interface_residues_pdb_ids_str
    
    except Exception as e:
        print(f"Warning: Interface scoring failed: {e}")
        return {}, {}, ""


# ============================================================================
# Filter Functions
# ============================================================================

def check_filters(data_dict: Dict, filters: Dict) -> Tuple[bool, List[str]]:
    """Check if design passes all filter thresholds"""
    unmet_conditions = []
    
    for label, conditions in filters.items():
        if 'InterfaceAAs' in label:
            for aa, aa_conditions in conditions.items():
                if data_dict.get(label) is None:
                    continue
                value = data_dict.get(label, {}).get(aa)
                if value is None or aa_conditions["threshold"] is None:
                    continue
                if aa_conditions["higher"]:
                    if value < aa_conditions["threshold"]:
                        unmet_conditions.append(f"{label}_{aa}")
                else:
                    if value > aa_conditions["threshold"]:
                        unmet_conditions.append(f"{label}_{aa}")
        else:
            value = data_dict.get(label)
            if value is None or conditions["threshold"] is None:
                continue
            if conditions["higher"]:
                if value < conditions["threshold"]:
                    unmet_conditions.append(label)
            else:
                if value > conditions["threshold"]:
                    unmet_conditions.append(label)
    
    return (len(unmet_conditions) == 0), unmet_conditions


def calculate_averages(statistics_list: List[Dict], handle_aa: bool = False) -> Dict:
    """Calculate averages for multiple samples"""
    if not statistics_list:
        return {}
    
    sums = {}
    aa_sums = {}
    count = len(statistics_list)
    
    for stats in statistics_list:
        for stat, value in stats.items():
            if value is None:
                continue
            
            if handle_aa and stat == 'InterfaceAAs' and isinstance(value, dict):
                for aa, aa_count in value.items():
                    if aa not in aa_sums:
                        aa_sums[aa] = 0
                    aa_sums[aa] += aa_count
            else:
                if stat not in sums:
                    sums[stat] = 0
                if isinstance(value, (int, float)):
                    sums[stat] += value
    
    averages = {stat: round(total / count, 2) for stat, total in sums.items()}
    
    if handle_aa and aa_sums:
        aa_averages = {aa: round(total / count, 2) for aa, total in aa_sums.items()}
        averages['InterfaceAAs'] = aa_averages
    
    return averages


# ============================================================================
# Main Processing Function
# ============================================================================

def process_single_binder(args: Tuple) -> Dict:
    """Process a single binder folder"""
    binder_folder, filters, dssp_path, fast_mode, iptm_value, progress_info = args
    binder_name = os.path.basename(binder_folder)
    
    # 更新进度（如果提供了进度信息）
    if progress_info:
        counter, total, lock = progress_info
        with lock:
            counter.value += 1
            current = counter.value
        # 只显示进度，不显示每个binder的详细信息（减少输出）
        if current % 10 == 0 or current == 1:  # 每10个显示一次
            print(f"Progress: [{current}/{total}] ({current/total*100:.1f}%) - Processing: {binder_name} (iptm={iptm_value:.3f})")
    else:
        print(f"Processing: {binder_name} (iptm={iptm_value:.3f})")
    
    # Find all sample folders
    sample_folders = sorted([
        os.path.join(binder_folder, d) for d in os.listdir(binder_folder)
        if d.startswith('seed-1_sample-') and os.path.isdir(os.path.join(binder_folder, d))
    ])
    
    if len(sample_folders) != 5:
        print(f"Warning: {binder_name} does not have exactly 5 samples, skipping")
        return None
    
    # Process each sample
    sample_statistics = []
    temp_pdb_files = []
    
    with tempfile.TemporaryDirectory() as tmpdir:
        for idx, sample_folder in enumerate(sample_folders):
            # Find CIF file
            cif_files = [f for f in os.listdir(sample_folder) if f.endswith('_model.cif')]
            if not cif_files:
                print(f"Warning: No CIF file found in {sample_folder}")
                continue
            
            cif_file = os.path.join(sample_folder, cif_files[0])
            
            # Convert CIF to PDB
            temp_pdb = os.path.join(tmpdir, f"{os.path.basename(sample_folder)}.pdb")
            cif_to_pdb(cif_file, temp_pdb)
            clean_pdb(temp_pdb)
            
            # 快速模式：只分析第一个sample，其他只用于RMSD计算
            if fast_mode and idx > 0:
                # 快速模式下，只保存PDB用于RMSD计算
                temp_pdb_files.append(temp_pdb)
                continue
            
            # Convert TYS to TYR for PyRosetta
            temp_pdb_tyr = convert_tys_to_tyr_in_pdb(temp_pdb)
            temp_pdb_files.append(temp_pdb)
            
            # Relax structure
            relaxed_pdb = os.path.join(tmpdir, f"{os.path.basename(sample_folder)}_relaxed.pdb")
            pr_relax(temp_pdb_tyr, relaxed_pdb)
            
            # Calculate statistics
            stats = {}
            
            # Clash score
            stats['Unrelaxed_Clashes'] = calculate_clash_score(temp_pdb)
            stats['Relaxed_Clashes'] = calculate_clash_score(relaxed_pdb)
            
            # Interface scores
            interface_scores, interface_AA, interface_residues = score_interface(relaxed_pdb, 'B')
            stats.update(interface_scores)
            stats['InterfaceAAs'] = interface_AA
            stats['InterfaceResidues'] = interface_residues
            
            # Secondary structure
            if dssp_path:
                ss_results = calc_ss_percentage(temp_pdb, dssp_path, 'B')
                stats['Binder_Helix%'] = ss_results[0]
                stats['Binder_BetaSheet%'] = ss_results[1]
                stats['Binder_Loop%'] = ss_results[2]
                stats['Interface_Helix%'] = ss_results[3]
                stats['Interface_BetaSheet%'] = ss_results[4]
                stats['Interface_Loop%'] = ss_results[5]
                stats['i_pLDDT'] = ss_results[6]
                stats['ss_pLDDT'] = ss_results[7]
            
            sample_statistics.append(stats)
        
        # Calculate averages across samples (or use single sample in fast mode)
        if fast_mode:
            # 快速模式：使用第一个sample的数据作为代表
            average_stats = sample_statistics[0] if sample_statistics else {}
        else:
            # 标准模式：计算所有sample的平均值
            average_stats = calculate_averages(sample_statistics, handle_aa=True)
        
        # Calculate sample RMSD
        if len(temp_pdb_files) == 5:
            sample_rmsd = calculate_sample_rmsd(temp_pdb_files, 'B')
            average_stats['Sample_RMSD'] = sample_rmsd
        else:
            average_stats['Sample_RMSD'] = 999.0
        
        # Check TYS positive charge environment (using first sample)
        if temp_pdb_files:
            tys_check, tys_msg = check_tys_positive_charge_environment(temp_pdb_files[0])
            average_stats['TYS_Positive_Charge_OK'] = tys_check
            average_stats['TYS_Environment'] = tys_msg
        
        # Calculate interface SASA (using first relaxed sample)
        relaxed_files = [f for f in os.listdir(tmpdir) if f.endswith('_relaxed.pdb')]
        if relaxed_files:
            interface_sasa = calculate_interface_sasa(os.path.join(tmpdir, relaxed_files[0]))
            average_stats['Interface_SASA'] = interface_sasa
    
    # Apply filters
    pass_filters, unmet = check_filters(average_stats, filters)
    average_stats['Pass_Filters'] = pass_filters
    average_stats['Unmet_Filters'] = ';'.join(unmet) if unmet else 'None'
    average_stats['Binder_Name'] = binder_name
    average_stats['Initial_iptm'] = iptm_value  # 保存初始iptm值
    
    # Apply custom filters
    custom_filters_pass = True
    custom_filter_notes = []
    
    # Filter 1: TYS positive charge environment
    if not average_stats.get('TYS_Positive_Charge_OK', False):
        custom_filters_pass = False
        custom_filter_notes.append('TYS_environment')
    
    # Filter 2: Sample RMSD < 3Å
    if average_stats.get('Sample_RMSD', 999) >= 3.0:
        custom_filters_pass = False
        custom_filter_notes.append('Sample_RMSD')
    
    average_stats['Pass_Custom_Filters'] = custom_filters_pass
    average_stats['Custom_Filter_Notes'] = ';'.join(custom_filter_notes) if custom_filter_notes else 'None'
    average_stats['Pass_All_Filters'] = pass_filters and custom_filters_pass
    
    # 不再单独打印每个完成的binder，进度条已经显示了
    
    return average_stats


# ============================================================================
# Main Function
# ============================================================================

def find_executable(names):
    """Find executable in PATH or common locations"""
    import shutil
    for name in names if isinstance(names, list) else [names]:
        # Try system PATH first
        path = shutil.which(name)
        if path:
            return path
    return None


def check_iptm_wrapper(args):
    """Wrapper for parallel iptm checking"""
    folder, threshold = args
    return folder, check_iptm_threshold(folder, threshold)


def find_bindcraft_tools():
    """
    查找BindCraft自带的dssp和DAlphaBall.gcc
    模仿BindCraft的perform_advanced_settings_check逻辑
    """
    # 首先检查环境变量
    env_bindcraft = os.environ.get('BINDCRAFT_DIR') or os.environ.get('BINDCRAFT_HOME')
    
    # 可能的BindCraft安装位置
    possible_locations = [
        # 环境变量指定的位置（优先级最高）
        env_bindcraft,
        # 当前目录的父目录（如果在BindCraft项目内）
        os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'),
        # 用户主目录的常见位置
        os.path.expanduser('~/BindCraft'),
        os.path.expanduser('~/bindcraft'),
        os.path.expanduser('~/AI_proteindesign/BindCraft'),
        # 集群常见位置
        '/appsnew/home/liutao/liutao_syy/lustre1/BindCraft',  # 用户指定的集群路径
        os.path.expanduser('~/lustre1/BindCraft'),
        os.path.expanduser('~/liutao_syy/lustre1/BindCraft'),
        # Colab和其他常见位置
        '/content/bindcraft',
        '/opt/BindCraft',
        '/usr/local/BindCraft',
    ]
    
    # 过滤掉None值
    possible_locations = [loc for loc in possible_locations if loc]
    
    # 也尝试通过查找bindcraft.py来定位（限制深度避免太慢）
    try:
        import subprocess
        # 只在主目录的前几层查找，避免太慢
        result = subprocess.run(['find', os.path.expanduser('~'), '-maxdepth', '4', 
                               '-name', 'bindcraft.py', '-type', 'f'],
                              capture_output=True, text=True, timeout=5)
        if result.returncode == 0 and result.stdout.strip():
            bindcraft_py = result.stdout.strip().split('\n')[0]
            bindcraft_dir = os.path.dirname(bindcraft_py)
            if bindcraft_dir not in possible_locations:
                possible_locations.insert(0, bindcraft_dir)
    except:
        pass
    
    dssp_path = None
    dalphaball_path = None
    
    for location in possible_locations:
        if not os.path.isdir(location):
            continue
        
        # 检查functions目录
        functions_dir = os.path.join(location, 'functions')
        if os.path.isdir(functions_dir):
            # 检查dssp
            test_dssp = os.path.join(functions_dir, 'dssp')
            if os.path.exists(test_dssp):
                dssp_path = test_dssp
            
            # 检查DAlphaBall.gcc
            test_dalphaball = os.path.join(functions_dir, 'DAlphaBall.gcc')
            if os.path.exists(test_dalphaball):
                dalphaball_path = test_dalphaball
            
            # 如果找到了就返回
            if dssp_path or dalphaball_path:
                return dssp_path, dalphaball_path
    
    return dssp_path, dalphaball_path


def main():
    parser = argparse.ArgumentParser(description='TYSScopeHunter - Binder Filter for Pre-generated Binders')
    parser.add_argument('--input_dir', '-i', type=str, default='.',
                       help='Directory containing binder folders (default: current directory)')
    parser.add_argument('--output', '-o', type=str, default='bindcraft_filter_results.csv',
                       help='Output CSV file name')
    parser.add_argument('--filters', '-f', type=str, 
                       default=None,
                       help='Path to filters JSON file')
    parser.add_argument('--dssp', type=str, default=None,
                       help='Path to DSSP executable (auto-detect if not provided)')
    parser.add_argument('--dalphaball', type=str, default=None,
                       help='Path to DAlphaBall executable (optional)')
    parser.add_argument('--processes', '-p', type=int, default=None,
                       help='Number of parallel processes (default: CPU count - 5)')
    parser.add_argument('--skip-pyrosetta', action='store_true',
                       help='Skip PyRosetta-based calculations')
    parser.add_argument('--fast', action='store_true',
                       help='Fast mode: only analyze first sample in detail (5x faster)')
    parser.add_argument('--iptm-threshold', type=float, default=0.0,
                       help='Pre-filter: only process binders with iptm > threshold (default: 0.0, no filter)')
    
    args = parser.parse_args()
    
    if args.fast:
        print("="*70)
        print("FAST MODE ENABLED")
        print("Only first sample will be analyzed in detail")
        print("Speed improvement: ~5x faster")
        print("="*70)
    
    # 首先尝试自动查找BindCraft自带的工具
    print("Searching for BindCraft tools...")
    bindcraft_dssp, bindcraft_dalphaball = find_bindcraft_tools()
    
    # Find DSSP
    if args.dssp:
        dssp_path = args.dssp
        print(f"Using user-specified DSSP: {dssp_path}")
    elif bindcraft_dssp and os.path.exists(bindcraft_dssp):
        dssp_path = bindcraft_dssp
        print(f"✓ Found BindCraft DSSP: {dssp_path}")
    else:
        dssp_path = find_executable(['dssp', 'mkdssp', 'dssp-2', 'dssp-3'])
        if dssp_path:
            print(f"✓ Found system DSSP: {dssp_path}")
        else:
            dssp_path = None
            print("WARNING: DSSP not found. Secondary structure analysis will be skipped.")
            print("Tip: DSSP should be in BindCraft/functions/dssp")
    
    # Find DAlphaBall
    if args.dalphaball:
        dalphaball_path = args.dalphaball
        print(f"Using user-specified DAlphaBall: {dalphaball_path}")
    elif bindcraft_dalphaball and os.path.exists(bindcraft_dalphaball):
        dalphaball_path = bindcraft_dalphaball
        print(f"✓ Found BindCraft DAlphaBall: {dalphaball_path}")
    else:
        dalphaball_path = None
        print("WARNING: DAlphaBall not found. Buried unsaturated H-bonds will be skipped.")
        print("Tip: DAlphaBall should be in BindCraft/functions/DAlphaBall.gcc")
    
    # Initialize PyRosetta if available
    if PYROSETTA_AVAILABLE and not args.skip_pyrosetta:
        print("\nInitializing PyRosetta...")
        init_cmd = '-ignore_unrecognized_res -ignore_zero_occupancy -mute all'
        
        # Add DAlphaBall path if available
        if dalphaball_path and os.path.exists(dalphaball_path):
            init_cmd += f' -holes:dalphaball {dalphaball_path}'
            print(f"✓ PyRosetta will use DAlphaBall: {dalphaball_path}")
        
        pr.init(init_cmd)
        print("✓ PyRosetta initialized successfully")
    
    # Load filters
    if args.filters and os.path.exists(args.filters):
        with open(args.filters, 'r') as f:
            filters = json.load(f)
        print(f"Loaded filters from: {args.filters}")
    else:
        # Use default filters (simplified version)
        print("Using default filters")
        filters = {
            "Average_pLDDT": {"threshold": 0.8, "higher": True},
            "Average_pTM": {"threshold": 0.55, "higher": True},
            "Average_i_pTM": {"threshold": 0.5, "higher": True},
            "Average_Binder_Energy_Score": {"threshold": 0, "higher": False},
            "Average_dG": {"threshold": 0, "higher": False},
            "Average_ShapeComplementarity": {"threshold": 0.6, "higher": True},
            "Average_n_InterfaceResidues": {"threshold": 7, "higher": True},
            "Average_n_InterfaceHbonds": {"threshold": 3, "higher": True}
        }
    
    # Find all binder folders
    input_dir = os.path.abspath(args.input_dir)
    all_binder_folders = [
        os.path.join(input_dir, d) for d in os.listdir(input_dir)
        if os.path.isdir(os.path.join(input_dir, d)) and 
        any(f.startswith('seed-1_sample-') for f in os.listdir(os.path.join(input_dir, d)))
    ]
    
    print(f"\nFound {len(all_binder_folders)} binder folders")
    
    # Determine number of processes (需要在预筛选前定义)
    n_processes = args.processes if args.processes else max(1, cpu_count() - 5)
    
    # Pre-filter by iptm threshold
    if args.iptm_threshold > 0.0:
        print(f"Pre-filtering by iptm > {args.iptm_threshold}...")
        print(f"Reading {len(all_binder_folders)} JSON files in parallel...")
        
        # 使用多进程并行读取JSON文件
        check_args = [(folder, args.iptm_threshold) for folder in all_binder_folders]
        
        with Pool(processes=min(n_processes, 20)) as pool:
            results = pool.map(check_iptm_wrapper, check_args)
        
        binder_folders_with_iptm = [(folder, iptm) for folder, (passed, iptm) in results if passed]
        
        print(f"✓ {len(binder_folders_with_iptm)} binders passed iptm threshold (> {args.iptm_threshold})")
        print(f"  Skipping {len(all_binder_folders) - len(binder_folders_with_iptm)} binders with low iptm")
        
        if len(binder_folders_with_iptm) == 0:
            print("\nNo binders passed iptm threshold. Exiting.")
            return
        
        # 显示iptm分布统计
        iptm_values = [iptm for _, iptm in binder_folders_with_iptm]
        print(f"\niptm distribution of selected binders:")
        print(f"  Min: {min(iptm_values):.3f}")
        print(f"  Max: {max(iptm_values):.3f}")
        print(f"  Mean: {np.mean(iptm_values):.3f}")
        print(f"  Median: {np.median(iptm_values):.3f}")
        
        binder_folders = [folder for folder, _ in binder_folders_with_iptm]
        binder_iptm_dict = {folder: iptm for folder, iptm in binder_folders_with_iptm}
    else:
        print("No iptm pre-filtering (threshold = 0.0)")
        binder_folders = all_binder_folders
        binder_iptm_dict = {folder: 0.0 for folder in binder_folders}
    
    print(f"\nWill process {len(binder_folders)} binder folders")
    print(f"Using {n_processes} parallel processes")
    print("="*70)
    print("Starting processing...")
    print("="*70)
    
    # 创建进度跟踪器
    manager = Manager()
    counter = manager.Value('i', 0)
    lock = manager.Lock()
    total_to_process = len(binder_folders)
    progress_info = (counter, total_to_process, lock)
    
    # Process binders in parallel
    process_args = [(folder, filters, dssp_path, args.fast, binder_iptm_dict[folder], progress_info) 
                    for folder in binder_folders]
    
    with Pool(processes=n_processes) as pool:
        results = pool.map(process_single_binder, process_args)
    
    print(f"\n{'='*70}")
    print(f"✓ All {total_to_process} binders processed!")
    print(f"{'='*70}")
    
    # Filter out None results
    results = [r for r in results if r is not None]
    
    # Convert to DataFrame and save
    if results:
        df = pd.DataFrame(results)
        
        # Reorder columns to put important ones first
        priority_cols = ['Binder_Name', 'Initial_iptm', 'Pass_All_Filters', 'Pass_Filters', 
                        'Pass_Custom_Filters', 'TYS_Positive_Charge_OK', 'Sample_RMSD', 'Interface_SASA']
        other_cols = [c for c in df.columns if c not in priority_cols]
        df = df[priority_cols + other_cols]
        
        df.to_csv(args.output, index=False)
        print(f"\nResults saved to: {args.output}")
        print(f"Total processed: {len(results)}")
        print(f"Passed all filters: {df['Pass_All_Filters'].sum()}")
        print(f"Pass rate: {df['Pass_All_Filters'].sum() / len(results) * 100:.1f}%")
    else:
        print("No results to save")


if __name__ == '__main__':
    main()

