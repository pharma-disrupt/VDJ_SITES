"""
Main pipeline for processing TCR input files.

Orchestrates file detection, parsing, and germline gene mapping.
"""

from typing import Dict, List, Optional, Any

from .models import TCRChainInput, GeneCallResult, ProcessedTCR
from .file_detect import detect_file_type, FileType
from .fasta_parser import parse_fasta
from .pdb_parser import parse_pdb_tcr_only, parse_pdb_pmhc_complex
from .gene_mapper import GeneMapper
from .reference_db import get_reference_db


# Maximum file size in bytes (4.5MB for Vercel Hobby tier)
MAX_FILE_SIZE = 4.5 * 1024 * 1024


def process_tcr_input(
    content: bytes,
    filename: Optional[str] = None,
    file_type_override: Optional[str] = None,
    molecule_type: Optional[str] = None,
    tcr_chains: Optional[List[str]] = None,
) -> ProcessedTCR:
    """
    Main entry point for processing TCR input files.
    
    Args:
        content: Raw file content as bytes
        filename: Optional filename for type detection
        file_type_override: Override auto-detected file type ('pdb', 'mmcif', 'fasta')
        molecule_type: For PDB, specify 'tcr_only' or 'pmhc_complex'
        tcr_chains: For pMHC-TCR complexes, list of chain IDs to extract
        
    Returns:
        ProcessedTCR with gene call results for all chains
        
    Raises:
        ValueError: If file is invalid or too large
    """
    warnings = []
    
    # Check file size
    if len(content) > MAX_FILE_SIZE:
        raise ValueError(
            f"File too large ({len(content) / 1024 / 1024:.1f}MB). "
            f"Maximum size is {MAX_FILE_SIZE / 1024 / 1024:.1f}MB"
        )
    
    # Detect file type
    if file_type_override:
        file_type = FileType(file_type_override.lower())
    else:
        file_type, detected_molecule = detect_file_type(content, filename)
        if molecule_type is None:
            molecule_type = detected_molecule
    
    if file_type == FileType.UNKNOWN:
        raise ValueError("Unable to detect file format. Please specify the file type.")
    
    # Convert content to string for parsing
    try:
        text_content = content.decode("utf-8", errors="ignore")
    except Exception:
        text_content = content.decode("latin-1", errors="ignore")
    
    # Parse based on file type
    chains: List[TCRChainInput] = []
    
    if file_type in (FileType.PDB, FileType.MMCIF):
        if molecule_type == "pmhc_complex":
            chains = parse_pdb_pmhc_complex(
                text_content,
                source=f"pdb_pmhc_complex",
                tcr_chains=tcr_chains,
            )
        else:
            # Default to TCR-only
            chains = parse_pdb_tcr_only(
                text_content,
                source="pdb_tcr_only",
            )
    elif file_type == FileType.FASTA:
        chains = parse_fasta(text_content, source="fasta")
    
    if not chains:
        raise ValueError("No valid TCR chains found in the input file.")
    
    # Map each chain to germline genes
    mapper = GeneMapper()
    results: List[GeneCallResult] = []
    
    for chain in chains:
        try:
            result = mapper.map_chain(chain)
            results.append(result)
        except Exception as e:
            warnings.append(f"Failed to map chain {chain.chain_id}: {str(e)}")
    
    return ProcessedTCR(
        file_type=file_type.value,
        molecule_type=molecule_type,
        chains=results,
        warnings=warnings,
    )


def process_with_options(
    content: bytes,
    options: Dict[str, Any],
    filename: Optional[str] = None,
) -> ProcessedTCR:
    """
    Process TCR input with user-provided options.
    
    Args:
        content: Raw file content as bytes
        options: Dictionary with keys:
            - file_type: 'pdb', 'mmcif', or 'fasta'
            - molecule_type: 'tcr_only' or 'pmhc_complex' (for PDB)
            - tcr_chains: list of chain IDs (for pMHC-TCR)
        filename: Optional original filename
        
    Returns:
        ProcessedTCR with results
    """
    return process_tcr_input(
        content=content,
        filename=filename,
        file_type_override=options.get("file_type"),
        molecule_type=options.get("molecule_type"),
        tcr_chains=options.get("tcr_chains"),
    )


def get_processing_info() -> Dict[str, Any]:
    """
    Get information about the processing pipeline and reference data.
    
    Returns:
        Dictionary with pipeline metadata
    """
    ref_db = get_reference_db()
    ref_info = ref_db.get_info()
    
    return {
        "version": "0.1.0",
        "max_file_size_mb": MAX_FILE_SIZE / 1024 / 1024,
        "supported_formats": ["PDB", "mmCIF", "FASTA"],
        "supported_molecule_types": ["tcr_only", "pmhc_complex"],
        "reference_data": ref_info,
        "limitations": [
            "D gene calls from protein sequence alone have low confidence",
            "PDB structures with missing residues may yield truncated sequences",
            "This tool is for research purposes only, not clinical use",
        ],
    }
