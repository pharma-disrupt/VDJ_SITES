"""
Data models for TCR germline gene mapping.
"""

from dataclasses import dataclass, field
from typing import Optional


@dataclass
class TCRChainInput:
    """
    Represents a single TCR chain input for processing.
    
    Attributes:
        chain_id: Identifier for the chain (e.g., 'A', 'B', or from FASTA header)
        sequence: Amino acid sequence of the chain
        source: Origin of the sequence ("pdb_tcr_only", "pdb_pmhc_complex", or "fasta")
        inferred_chain_type: Predicted chain type if known (alpha, beta, gamma, delta)
    """
    chain_id: str
    sequence: str
    source: str
    inferred_chain_type: Optional[str] = None


@dataclass
class GeneCallResult:
    """
    Result of germline gene assignment for a single TCR chain.
    
    Attributes:
        chain_id: Identifier for the chain
        chain_type: Type of chain (alpha, beta, gamma, delta)
        v_gene: V gene family name (e.g., TRAV1)
        v_allele: V gene allele (e.g., *01)
        v_identity_pct: Percent identity to reference V gene
        j_gene: J gene family name (e.g., TRAJ1)
        j_allele: J gene allele
        j_identity_pct: Percent identity to reference J gene
        d_gene: D gene family name (beta/delta chains only, may be None)
        d_confidence: Confidence level for D gene call (low/medium/high) or None
        c_gene: Constant gene name (e.g., TRAC, TRBC1)
        cdr3_sequence: The extracted CDR3 amino acid sequence
        notes: List of warnings or informational notes about the call
    """
    chain_id: str
    chain_type: str
    v_gene: str
    v_allele: str
    v_identity_pct: float
    j_gene: str
    j_allele: str
    j_identity_pct: float
    d_gene: Optional[str]
    d_confidence: Optional[str]
    c_gene: str
    cdr3_sequence: str
    notes: list = field(default_factory=list)


@dataclass
class ProcessedTCR:
    """
    Complete result of processing a TCR input file.
    
    Attributes:
        file_type: Detected file format (PDB, mmCIF, FASTA)
        molecule_type: For PDB files, whether TCR-only or pMHC-TCR complex
        chains: List of gene call results for each chain
        warnings: Any warnings generated during processing
    """
    file_type: str
    molecule_type: Optional[str]
    chains: list = field(default_factory=list)
    warnings: list = field(default_factory=list)
