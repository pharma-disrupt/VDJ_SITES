"""
FASTA file parser for TCR sequences.

Handles both amino acid and nucleotide FASTA files, with automatic
translation of nucleotide sequences.
"""

from typing import List, Optional
from io import StringIO
from Bio import SeqIO
from Bio.Seq import Seq

from .models import TCRChainInput


def parse_fasta(content: str, source: str = "fasta") -> List[TCRChainInput]:
    """
    Parse a FASTA file and extract TCR chain sequences.
    
    Args:
        content: FASTA file content as string
        source: Source identifier ("fasta" or custom)
        
    Returns:
        List of TCRChainInput objects
        
    Notes:
        - Automatically detects nucleotide vs amino acid sequences
        - Translates nucleotide sequences to amino acids
        - Handles multiple sequences in one file
    """
    chains = []
    
    try:
        # Parse FASTA content
        handle = StringIO(content.strip())
        records = list(SeqIO.parse(handle, "fasta"))
    except Exception as e:
        raise ValueError(f"Failed to parse FASTA content: {e}")
    
    for record in records:
        chain_id = record.id.split()[0]  # Take first word of header
        sequence = str(record.seq).upper()
        
        # Check if this is a nucleotide sequence
        if _is_nucleotide(sequence):
            # Translate to amino acid
            try:
                seq_obj = Seq(sequence)
                # Try all three forward frames, pick the longest ORF
                translated = _translate_best_frame(seq_obj)
                sequence = translated
            except Exception:
                # If translation fails, keep original (might be aa already)
                pass
        
        # Clean up sequence (remove stop codons, whitespace)
        sequence = sequence.replace("*", "").replace(" ", "").replace("\n", "")
        
        # Try to infer chain type from header
        inferred_type = _infer_chain_type_from_header(record.description)
        
        chains.append(TCRChainInput(
            chain_id=chain_id,
            sequence=sequence,
            source=source,
            inferred_chain_type=inferred_type,
        ))
    
    return chains


def _is_nucleotide(sequence: str) -> bool:
    """
    Check if a sequence appears to be nucleotide rather than amino acid.
    
    Heuristic: >50% of characters are A, C, G, T, U, N
    """
    nucleotides = set("ACGTUN")
    total = len(sequence)
    if total == 0:
        return False
    
    nuc_count = sum(1 for c in sequence if c in nucleotides)
    return nuc_count / total > 0.5


def _translate_best_frame(seq: Seq) -> str:
    """
    Translate a nucleotide sequence in the best reading frame.
    
    Tries all three forward frames and returns the longest translation
    without internal stop codons.
    """
    best_translation = ""
    
    for frame in range(3):
        try:
            # Trim to multiple of 3
            trimmed = seq[frame:]
            trim_len = (len(trimmed) // 3) * 3
            trimmed = trimmed[:trim_len]
            
            if len(trimmed) < 3:
                continue
            
            # Translate
            translated = str(trimmed.translate(to_stop=False))
            
            # Remove trailing stop codon if present
            if translated.endswith("*"):
                translated = translated[:-1]
            
            # Check for internal stops (prefer frames without them)
            has_internal_stops = "*" in translated
            
            if not has_internal_stops and len(translated) > len(best_translation):
                best_translation = translated.replace("*", "")
            elif has_internal_stops and not best_translation:
                # Use this as fallback, removing internal stops
                candidate = translated.replace("*", "X")
                if len(candidate) > len(best_translation):
                    best_translation = candidate
                    
        except Exception:
            continue
    
    return best_translation.replace("*", "")


def _infer_chain_type_from_header(header: str) -> Optional[str]:
    """
    Try to infer chain type from FASTA header description.
    
    Looks for keywords like "alpha", "beta", "TRA", "TRB", etc.
    """
    header_lower = header.lower()
    
    # Direct chain type mentions
    if "alpha" in header_lower or "tra" in header_lower:
        return "alpha"
    if "beta" in header_lower or "trb" in header_lower:
        return "beta"
    if "gamma" in header_lower or "trg" in header_lower:
        return "gamma"
    if "delta" in header_lower or "trd" in header_lower:
        return "delta"
    
    # Gene segment mentions
    if "trav" in header_lower or "traj" in header_lower or "trac" in header_lower:
        return "alpha"
    if "trbv" in header_lower or "trbj" in header_lower or "trbc" in header_lower:
        return "beta"
    if "trgv" in header_lower or "trgj" in header_lower or "trgc" in header_lower:
        return "gamma"
    if "trdv" in header_lower or "trdj" in header_lower or "trdc" in header_lower:
        return "delta"
    
    return None
