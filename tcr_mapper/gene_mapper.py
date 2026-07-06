"""
Germline gene mapping using pairwise alignment.

Uses Biopython's PairwiseAligner to align TCR sequences against
reference V, D, J, and C gene databases.
"""

from typing import Dict, List, Optional, Tuple
from Bio.Align import PairwiseAligner

from .models import GeneCallResult, TCRChainInput
from .reference_db import ReferenceDB, get_reference_db


# CDR3 extraction patterns
# Conserved cysteine at end of V region (position 104 in IMGT numbering)
V_REGION_CYS_PATTERN = "C"

# Conserved F/W-G-X-G motif at start of J region
J_REGION_FGXG_PATTERN = ["FGXG", "WGXG", "FGSG", "WGXG"]


class GeneMapper:
    """
    Maps TCR sequences to germline V, D, J, and C genes.
    
    Uses local pairwise alignment to find best matches in reference database.
    """
    
    def __init__(self, reference_db: Optional[ReferenceDB] = None):
        """
        Initialize the gene mapper.
        
        Args:
            reference_db: Reference database instance. If None, uses global singleton.
        """
        self.ref_db = reference_db or get_reference_db()
        
        # Configure aligner for protein sequences
        self.aligner = PairwiseAligner()
        self.aligner.mode = "local"
        self.aligner.match_score = 2
        self.aligner.mismatch_score = -1
        self.aligner.open_gap_score = -2
        self.aligner.extend_gap_score = -0.5
    
    def map_chain(self, chain: TCRChainInput) -> GeneCallResult:
        """
        Map a single TCR chain to its germline genes.
        
        Args:
            chain: TCR chain input with sequence
            
        Returns:
            GeneCallResult with V, D, J, C assignments and CDR3
        """
        sequence = chain.sequence
        chain_type = chain.inferred_chain_type
        
        # If chain type not inferred, try to determine it
        if chain_type is None:
            chain_type = self._determine_chain_type(sequence)
        
        notes = []
        
        # Get relevant reference genes
        v_genes = self.ref_db.get_v_genes(chain_type)
        j_genes = self.ref_db.get_j_genes(chain_type)
        c_genes = self.ref_db.get_c_genes_for_chain(chain_type)
        
        # Perform V gene alignment
        v_gene, v_allele, v_identity = self._find_best_match(sequence, v_genes)
        if not v_gene:
            notes.append("V gene match below confidence threshold")
        
        # Perform J gene alignment
        j_gene, j_allele, j_identity = self._find_best_match(sequence, j_genes)
        if not j_gene:
            notes.append("J gene match below confidence threshold")
        
        # Perform C gene alignment
        c_gene, c_allele, c_identity = self._find_best_match(sequence, c_genes)
        if not c_gene:
            notes.append("C gene match below confidence threshold")
            # Use default based on chain type
            c_gene = self._get_default_c_gene(chain_type)
        
        # D gene assignment (beta/delta only, low confidence from protein)
        d_gene = None
        d_confidence = None
        if chain_type in ("beta", "delta"):
            notes.append("D gene assignment from protein sequence alone has low confidence")
            d_confidence = "low"
        
        # Extract CDR3
        cdr3 = self._extract_cdr3(sequence, v_gene, j_gene)
        if not cdr3:
            notes.append("CDR3 could not be reliably extracted")
            cdr3 = ""
        
        return GeneCallResult(
            chain_id=chain.chain_id,
            chain_type=chain_type,
            v_gene=v_gene or "Unknown",
            v_allele=v_allele or "*00",
            v_identity_pct=v_identity or 0.0,
            j_gene=j_gene or "Unknown",
            j_allele=j_allele or "*00",
            j_identity_pct=j_identity or 0.0,
            d_gene=d_gene,
            d_confidence=d_confidence,
            c_gene=c_gene,
            cdr3_sequence=cdr3,
            notes=notes,
        )
    
    def _determine_chain_type(self, sequence: str) -> str:
        """
        Determine chain type by aligning against constant region references.
        
        Returns one of: alpha, beta, gamma, delta
        """
        # Try aligning against each chain type's constant region
        best_score = -1
        best_type = "alpha"  # Default
        
        for chain_type in ["alpha", "beta", "gamma", "delta"]:
            c_genes = self.ref_db.get_c_genes_for_chain(chain_type)
            for gene_id, c_seq in c_genes.items():
                alignments = self.aligner.align(sequence, c_seq)
                if alignments and len(alignments) > 0:
                    score = alignments[0].score
                    if score > best_score:
                        best_score = score
                        best_type = chain_type
        
        return best_type
    
    def _find_best_match(
        self,
        query: str,
        references: Dict[str, str],
        min_identity: float = 30.0,
    ) -> Tuple[Optional[str], Optional[str], Optional[float]]:
        """
        Find the best matching reference sequence.
        
        Args:
            query: Query sequence
            references: Dictionary of reference sequences
            min_identity: Minimum percent identity to report a match
            
        Returns:
            Tuple of (gene_name, allele, percent_identity) or (None, None, None)
        """
        if not references:
            return None, None, None
        
        best_gene = None
        best_allele = None
        best_identity = 0.0
        best_score = -float("inf")
        
        for gene_id, ref_seq in references.items():
            try:
                alignments = self.aligner.align(query, ref_seq)
                if not alignments or len(alignments) == 0:
                    continue
                
                best_alignment = alignments[0]
                score = best_alignment.score
                
                # Calculate percent identity
                aligned_query = best_alignment[0]
                aligned_ref = best_alignment[1]
                
                matches = sum(
                    1 for q, r in zip(aligned_query, aligned_ref)
                    if q == r and q != "-"
                )
                alignment_length = len(aligned_query)
                
                if alignment_length > 0:
                    identity = (matches / alignment_length) * 100
                else:
                    identity = 0.0
                
                if score > best_score and identity >= min_identity:
                    best_score = score
                    best_identity = identity
                    # Parse gene ID (e.g., "TRAV1*01" -> gene="TRAV1", allele="*01")
                    if "*" in gene_id:
                        best_gene, best_allele = gene_id.split("*", 1)
                        best_allele = "*" + best_allele
                    else:
                        best_gene = gene_id
                        best_allele = "*01"
                        
            except Exception:
                continue
        
        if best_identity < min_identity:
            return None, None, None
        
        return best_gene, best_allele, round(best_identity, 1)
    
    def _extract_cdr3(
        self,
        sequence: str,
        v_gene: Optional[str],
        j_gene: Optional[str],
    ) -> str:
        """
        Extract the CDR3 region from a TCR chain sequence.
        
        CDR3 is defined as the region between:
        - The conserved cysteine at position ~104 (end of V FR3)
        - The conserved F/W-G-X-G motif at the start of J
        
        Args:
            sequence: Full chain sequence
            v_gene: Assigned V gene (for reference)
            j_gene: Assigned J gene (for reference)
            
        Returns:
            CDR3 amino acid sequence (including boundary residues)
        """
        if len(sequence) < 100:
            return ""
        
        # Find the conserved cysteine (typically in last third of V region)
        # Search in the N-terminal portion of the sequence
        v_region_end = len(sequence) // 2  # Approximate V/J boundary
        
        cys_pos = -1
        for i in range(v_region_end - 20, v_region_end + 20):
            if 0 <= i < len(sequence) and sequence[i] == "C":
                # Check if this is in a reasonable context
                cys_pos = i
                break
        
        # Find the J region FGXG motif
        j_start = -1
        for motif in ["FGXG", "WGSG", "FGGG", "WGQG", "FXXXG"]:
            # Simple pattern matching
            for i in range(len(sequence) - 4):
                if i < len(sequence) - 3:
                    segment = sequence[i:i+4]
                    if self._match_motif(segment, motif.replace("X", ".")):
                        j_start = i
                        break
            if j_start >= 0:
                break
        
        # Alternative: look for specific J gene motifs
        if j_start < 0:
            for motif in ["FGXG", "WGSG"]:
                for i in range(len(sequence) - 3):
                    seg = sequence[i:i+4]
                    if ((motif[0] == seg[0] or motif[0] == 'X') and
                        (motif[1] == seg[1] or motif[1] == 'X') and
                        (motif[2] == seg[2] or motif[2] == 'X') and
                        (motif[3] == seg[3] or motif[3] == 'X')):
                        j_start = i
                        break
                if j_start >= 0:
                    break
        
        # Refine search for FGXG pattern
        if j_start < 0:
            # Look for F or W followed by G within 3 residues
            for i in range(len(sequence) - 4):
                if sequence[i] in "FW":
                    for j in range(i+1, min(i+4, len(sequence))):
                        if sequence[j] == "G":
                            # Check for another G nearby
                            for k in range(j+1, min(j+3, len(sequence))):
                                if sequence[k] == "G":
                                    j_start = i
                                    break
                            if j_start >= 0:
                                break
                if j_start >= 0:
                    break
        
        # If still not found, use heuristic positions
        if j_start < 0:
            j_start = len(sequence) - 20  # Approximate
        
        # Extract CDR3
        if cys_pos >= 0 and j_start > cys_pos:
            cdr3 = sequence[cys_pos:j_start]
            # Clean up - ensure it starts with C and has reasonable length
            if len(cdr3) >= 5 and len(cdr3) <= 35:
                return cdr3
        
        # Fallback: try to find C and FGXG more flexibly
        c_positions = [i for i, aa in enumerate(sequence) if aa == "C"]
        
        # Look for FGXG-like patterns
        fgxg_positions = []
        for i in range(len(sequence) - 3):
            if sequence[i] in "FW" and sequence[i+1:i+4].count("G") >= 1:
                fgxg_positions.append(i)
        
        # Find best CDR3 between a C and an FGXG
        best_cdr3 = ""
        for c_pos in c_positions:
            for fgxg_pos in fgxg_positions:
                if fgxg_pos > c_pos:
                    candidate = sequence[c_pos:fgxg_pos]
                    if 8 <= len(candidate) <= 25:
                        if len(candidate) > len(best_cdr3):
                            best_cdr3 = candidate
        
        return best_cdr3
    
    def _match_motif(self, seq: str, pattern: str) -> bool:
        """Check if sequence matches a motif pattern."""
        if len(seq) != len(pattern):
            return False
        for s, p in zip(seq, pattern):
            if p != "." and p != s:
                return False
        return True
    
    def _get_default_c_gene(self, chain_type: str) -> str:
        """Get default C gene name for a chain type."""
        defaults = {
            "alpha": "TRAC",
            "beta": "TRBC1",
            "gamma": "TRGC",
            "delta": "TRDC",
        }
        return defaults.get(chain_type, "Unknown")


def map_chain_to_germline(
    chain: TCRChainInput,
    reference_db: Optional[ReferenceDB] = None,
) -> GeneCallResult:
    """
    Convenience function to map a single chain to germline genes.
    
    Args:
        chain: TCR chain input
        reference_db: Optional reference database
        
    Returns:
        GeneCallResult with gene assignments
    """
    mapper = GeneMapper(reference_db)
    return mapper.map_chain(chain)
