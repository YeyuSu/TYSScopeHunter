"""
Functions for loading structure files (PDB/CIF)
"""

from Bio.PDB import PDBParser, MMCIFParser
from pathlib import Path


def load_structure_file(structure_file: str):
    """
    Load a structure file (PDB or CIF format).
    
    Args:
        structure_file: Path to PDB or CIF file
    
    Returns:
        BioPython Structure object
    
    Raises:
        ValueError: If file format is not supported
        Exception: If parsing fails
    """
    file_path = Path(structure_file)
    
    if not file_path.exists():
        raise FileNotFoundError(f"Structure file not found: {structure_file}")
    
    if structure_file.endswith('.cif'):
        parser = MMCIFParser(QUIET=True)
    elif structure_file.endswith('.pdb'):
        parser = PDBParser(QUIET=True)
    else:
        raise ValueError(f"Unsupported file format: {structure_file}. Expected .pdb or .cif")
    
    structure = parser.get_structure('structure', structure_file)
    return structure

