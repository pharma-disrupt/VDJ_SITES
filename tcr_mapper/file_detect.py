"""
File type detection for uploaded files.

Detects whether a file is PDB, mmCIF, or FASTA format based on
extension and content sniffing.
"""

from enum import Enum
from typing import Tuple, Optional
import io


class FileType(str, Enum):
    """Supported file types."""
    PDB = "pdb"
    MMCIF = "mmcif"
    FASTA = "fasta"
    UNKNOWN = "unknown"


def detect_file_type(content: bytes, filename: Optional[str] = None) -> Tuple[FileType, str]:
    """
    Detect the file type from content and optionally filename.
    
    Args:
        content: Raw file content as bytes
        filename: Optional filename for extension-based hints
        
    Returns:
        Tuple of (detected FileType, detected molecule type hint for PDB)
        
    Molecule type hints for PDB:
        - "tcr_only": Likely contains only TCR chains
        - "pmhc_complex": Likely contains pMHC-TCR complex
        - "unknown": Cannot determine
    """
    # Try extension-based detection first
    if filename:
        ext = filename.lower().split(".")[-1] if "." in filename else ""
        if ext in ("pdb", "ent"):
            return FileType.PDB, "unknown"
        elif ext in ("cif", "mmcif"):
            return FileType.MMCIF, "unknown"
        elif ext in ("fasta", "fa", "faa", "txt"):
            return FileType.FASTA, "unknown"
    
    # Content-based detection
    try:
        text = content.decode("utf-8", errors="ignore")
    except Exception:
        text = content.decode("latin-1", errors="ignore")
    
    lines = text.strip().split("\n")
    if not lines:
        return FileType.UNKNOWN, "unknown"
    
    first_line = lines[0].strip()
    
    # Check for FASTA format (starts with >)
    if first_line.startswith(">"):
        return FileType.FASTA, "unknown"
    
    # Check for mmCIF format (starts with data_ or loop_)
    if first_line.startswith("data_") or first_line.startswith("loop_"):
        return FileType.MMCIF, "unknown"
    
    # Check for PDB format (HEADER, TITLE, COMPND, ATOM, HETATM records)
    pdb_indicators = 0
    has_atom = False
    has_hetatm = False
    
    for line in lines[:100]:  # Check first 100 lines
        stripped = line.strip()
        if stripped.startswith(("HEADER", "TITLE", "COMPND", "SOURCE", "KEYWDS")):
            pdb_indicators += 1
        if stripped.startswith("ATOM"):
            has_atom = True
        if stripped.startswith("HETATM"):
            has_hetatm += 1
    
    if pdb_indicators >= 2 or (has_atom and pdb_indicators >= 1):
        # Try to guess molecule type for PDB
        molecule_type = _guess_pdb_molecule_type(text, has_hetatm)
        return FileType.PDB, molecule_type
    
    return FileType.UNKNOWN, "unknown"


def _guess_pdb_molecule_type(text: str, has_hetatm: int) -> str:
    """
    Guess whether a PDB file contains TCR-only or pMHC-TCR complex.
    
    Heuristics:
    - Look for chain IDs D and E (IMGT/STCRDab convention for TCR in complexes)
    - Check for peptide ligands (HETATM with small molecules)
    - Count chains and estimate sizes
    """
    lines = text.split("\n")
    
    # Collect unique chain IDs from ATOM records
    atom_chains = set()
    hetatm_chains = set()
    
    for line in lines:
        if line.startswith("ATOM  "):
            if len(line) > 21:
                chain_id = line[21]
                if chain_id != " ":
                    atom_chains.add(chain_id)
        elif line.startswith("HETATM"):
            if len(line) > 21:
                chain_id = line[21]
                if chain_id != " ":
                    hetatm_chains.add(chain_id)
    
    # Check for chains D and E (TCR convention in complexes)
    has_d_chain = "D" in atom_chains
    has_e_chain = "E" in atom_chains
    
    # Check for peptide (usually chain C or other, small size)
    # and MHC (chains A and B typically)
    has_a_chain = "A" in atom_chains
    has_b_chain = "B" in atom_chains
    
    # If we have chains A, B (MHC) and D, E (TCR), it's likely a complex
    if (has_a_chain or has_b_chain) and (has_d_chain or has_e_chain):
        return "pmhc_complex"
    
    # If we have HETATMs that might be a peptide
    if has_hetatm > 50 and (has_d_chain or has_e_chain):
        return "pmhc_complex"
    
    # Default to TCR-only if we can't determine
    return "tcr_only"
