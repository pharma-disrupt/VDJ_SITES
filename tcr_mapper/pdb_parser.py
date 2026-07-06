"""
PDB file parser for TCR structures.

Handles both TCR-only structures and pMHC-TCR complexes.
Extracts amino acid sequences from PDB chain coordinates.
"""

from typing import List, Optional, Tuple
from io import StringIO
from Bio.PDB import PDBParser, MMCIFParser

from .models import TCRChainInput


# Expected chain IDs for pMHC-TCR complexes (IMGT/STCRDab convention)
PMHC_TCR_CHAINS = {
    "mhc_h": ["A"],  # MHC heavy chain
    "mhc_l": ["B"],  # MHC light chain (beta-2 microglobulin)
    "peptide": ["C"],  # Peptide
    "tcr_alpha": ["D"],  # TCR alpha chain
    "tcr_beta": ["E"],  # TCR beta chain
}

# Typical sequence lengths for validation
LENGTH_RANGES = {
    "peptide": (8, 25),
    "mhc": (180, 350),
    "tcr": (180, 250),
    "tcr_v_domain": (90, 120),
}


def parse_pdb_tcr_only(content: str, source: str = "pdb_tcr_only") -> List[TCRChainInput]:
    """
    Parse a TCR-only PDB file and extract chain sequences.
    
    Args:
        content: PDB file content as string
        source: Source identifier
        
    Returns:
        List of TCRChainInput objects for each chain
    """
    chains = []
    warnings = []
    
    try:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("tcr", StringIO(content))
    except Exception as e:
        raise ValueError(f"Failed to parse PDB content: {e}")
    
    for model in structure:
        for chain in model:
            chain_id = chain.id
            sequence = _extract_chain_sequence(chain)
            
            if not sequence or len(sequence) < 50:
                warnings.append(f"Chain {chain_id}: sequence too short ({len(sequence)} residues), skipping")
                continue
            
            # Infer chain type based on sequence characteristics
            inferred_type = _infer_tcr_chain_type(sequence)
            
            chains.append(TCRChainInput(
                chain_id=chain_id,
                sequence=sequence,
                source=source,
                inferred_chain_type=inferred_type,
            ))
    
    return chains


def parse_pdb_pmhc_complex(
    content: str,
    source: str = "pdb_pmhc_complex",
    tcr_chains: Optional[List[str]] = None,
) -> List[TCRChainInput]:
    """
    Parse a pMHC-TCR complex PDB file and extract TCR chain sequences.
    
    Args:
        content: PDB file content as string
        source: Source identifier
        tcr_chains: Optional list of chain IDs to treat as TCR chains.
                   If None, uses default D and E.
        
    Returns:
        List of TCRChainInput objects for TCR chains only
    """
    chains = []
    warnings = []
    
    try:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("pmhc_tcr", StringIO(content))
    except Exception as e:
        raise ValueError(f"Failed to parse PDB content: {e}")
    
    # Default TCR chain IDs
    if tcr_chains is None:
        tcr_chains = ["D", "E"]
    
    # Collect all chains first
    all_chains = {}
    for model in structure:
        for chain in model:
            chain_id = chain.id
            if chain_id not in all_chains:
                sequence = _extract_chain_sequence(chain)
                all_chains[chain_id] = sequence
    
    # Extract specified TCR chains
    for chain_id in tcr_chains:
        if chain_id in all_chains:
            sequence = all_chains[chain_id]
            
            if not sequence:
                warnings.append(f"TCR chain {chain_id}: no sequence found")
                continue
                
            if len(sequence) < 50:
                warnings.append(f"TCR chain {chain_id}: sequence too short ({len(sequence)} residues)")
            
            # Infer chain type
            inferred_type = _infer_tcr_chain_type(sequence)
            
            chains.append(TCRChainInput(
                chain_id=chain_id,
                sequence=sequence,
                source=source,
                inferred_chain_type=inferred_type,
            ))
        else:
            warnings.append(f"TCR chain {chain_id}: not found in structure")
    
    # If no chains found with specified IDs, try auto-detection
    if not chains:
        warnings.append("Specified TCR chains not found, attempting auto-detection...")
        for chain_id, sequence in all_chains.items():
            if len(sequence) >= 150:  # TCR-sized
                inferred_type = _infer_tcr_chain_type(sequence)
                chains.append(TCRChainInput(
                    chain_id=chain_id,
                    sequence=sequence,
                    source=source,
                    inferred_chain_type=inferred_type,
                ))
    
    return chains


def _extract_chain_sequence(chain) -> str:
    """
    Extract amino acid sequence from a Bio.PDB Chain object.
    
    Uses three-letter to one-letter conversion for standard amino acids.
    Skips non-standard residues and handles missing residues gracefully.
    """
    # Three-letter to one-letter mapping
    aa_3to1 = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
        "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
        "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
        "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
        "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
        "SEC": "U",  # Selenocysteine
        "PYL": "O",  # Pyrrolysine
    }
    
    sequence = []
    prev_resseq = None
    
    for residue in chain:
        # Skip hetero residues (water, ligands, etc.)
        if residue.id[0] != " ":
            continue
        
        resname = residue.get_resname()
        resseq = residue.id[1]
        
        # Check for missing residues (gap in numbering)
        if prev_resseq is not None and resseq > prev_resseq + 1:
            # Could insert gap marker here if desired
            pass
        
        prev_resseq = resseq
        
        # Convert to one-letter code
        if resname in aa_3to1:
            sequence.append(aa_3to1[resname])
        else:
            sequence.append("X")  # Unknown residue
    
    return "".join(sequence)


def _infer_tcr_chain_type(sequence: str) -> Optional[str]:
    """
    Infer TCR chain type from sequence characteristics.
    
    Simple heuristic based on sequence length and composition.
    More sophisticated methods would use constant region alignment.
    """
    seq_len = len(sequence)
    
    # Alpha chains tend to be slightly shorter than beta
    # This is a very rough heuristic
    if seq_len < 200:
        # Could be alpha or gamma
        # Look for characteristic patterns
        if "C" in sequence[:150]:  # Conserved cysteine in V domain
            return "alpha"
    elif seq_len >= 200:
        # Could be beta or delta
        return "beta"
    
    return None


def validate_pmhc_complex(chains: dict) -> Tuple[bool, List[str]]:
    """
    Validate that a structure appears to be a pMHC-TCR complex.
    
    Args:
        chains: Dictionary of chain_id -> sequence
        
    Returns:
        Tuple of (is_valid, list of warnings)
    """
    warnings = []
    valid = True
    
    # Check for expected chain types by length
    peptide_found = False
    mhc_found = False
    tcr_found = False
    
    for chain_id, seq in chains.items():
        seq_len = len(seq)
        
        if LENGTH_RANGES["peptide"][0] <= seq_len <= LENGTH_RANGES["peptide"][1]:
            peptide_found = True
        elif LENGTH_RANGES["mhc"][0] <= seq_len <= LENGTH_RANGES["mhc"][1]:
            mhc_found = True
        elif LENGTH_RANGES["tcr"][0] <= seq_len <= LENGTH_RANGES["tcr"][1]:
            tcr_found = True
    
    if not peptide_found:
        warnings.append("No peptide-length chain found (expected 8-25 residues)")
    
    if not mhc_found:
        warnings.append("No MHC-length chain found (expected 180-350 residues)")
    
    if not tcr_found:
        warnings.append("No TCR-length chain found (expected 180-250 residues)")
        valid = False
    
    return valid, warnings
