"""
Reference database loader for IMGT germline gene sequences.

Loads FASTA files from the data/germline directory into memory
as dictionaries for fast lookup during alignment.
"""

from pathlib import Path
from typing import Dict, Optional
from Bio import SeqIO


# Mapping of chain types to their corresponding gene file prefixes
CHAIN_TO_GENES = {
    "alpha": {
        "v_prefix": "TRAV",
        "j_prefix": "TRAJ", 
        "c_file": "TRAC",
        "d_file": None,  # Alpha chains don't have D genes
    },
    "beta": {
        "v_prefix": "TRBV",
        "j_prefix": "TRBJ",
        "c_file": "TRBC",  # Will check both TRBC1 and TRBC2
        "d_file": None,  # D genes for beta are not well-defined at protein level
    },
    "gamma": {
        "v_prefix": "TRGV",
        "j_prefix": "TRGJ",
        "c_file": "TRGC",
        "d_file": None,
    },
    "delta": {
        "v_prefix": "TRDV",
        "j_prefix": "TRDJ",
        "c_file": "TRDC",
        "d_file": None,  # Similar to beta, D genes are tricky at protein level
    },
}


class ReferenceDB:
    """
    In-memory reference database for TCR germline genes.
    
    Loads and caches germline sequences from FASTA files on initialization.
    Thread-safe for read operations after initialization.
    """
    
    def __init__(self, germline_dir: Optional[Path] = None):
        """
        Initialize the reference database.
        
        Args:
            germline_dir: Path to directory containing germline FASTA files.
                         Defaults to package data/germline directory.
        """
        if germline_dir is None:
            # Default to package data directory - try multiple locations for serverless compatibility
            possible_dirs = [
                Path(__file__).parent.parent / "data" / "germline",  # Standard package layout
                Path(__file__).parent / "data" / "germline",  # API function layout (Vercel)
                Path("/var/task/data/germline"),  # Vercel deployment path
                Path("/var/task/api/data/germline"),  # Alternative Vercel path
            ]
            for d in possible_dirs:
                if d.exists():
                    germline_dir = d
                    break
            else:
                germline_dir = possible_dirs[0]  # Fall back to first option
        
        self.germline_dir = Path(germline_dir)
        
        # Gene sequence dictionaries
        self.v_genes: Dict[str, Dict[str, str]] = {}  # prefix -> {gene_id -> sequence}
        self.j_genes: Dict[str, Dict[str, str]] = {}
        self.c_genes: Dict[str, str] = {}  # gene_name -> sequence
        
        # Load all reference data
        self._load_all_genes()
    
    def _load_all_genes(self):
        """Load all germline gene sequences from FASTA files."""
        
        # Load V genes for each chain type
        for chain_type, genes in CHAIN_TO_GENES.items():
            v_prefix = genes["v_prefix"]
            v_file = self.germline_dir / f"{v_prefix}.fasta"
            if v_file.exists():
                self.v_genes[v_prefix] = self._load_fasta(v_file)
            
            j_prefix = genes["j_prefix"]
            j_file = self.germline_dir / f"{j_prefix}.fasta"
            if j_file.exists():
                self.j_genes[j_prefix] = self._load_fasta(j_file)
        
        # Load C genes (individual files)
        c_files = ["TRAC", "TRBC1", "TRBC2", "TRGC", "TRDC"]
        for c_file_name in c_files:
            c_file = self.germline_dir / f"{c_file_name}.fasta"
            if c_file.exists():
                sequences = self._load_fasta(c_file)
                for gene_id, seq in sequences.items():
                    self.c_genes[gene_id] = seq
    
    def _load_fasta(self, filepath: Path) -> Dict[str, str]:
        """
        Load a FASTA file into a dictionary.
        
        Args:
            filepath: Path to FASTA file
            
        Returns:
            Dictionary mapping sequence IDs to sequences
        """
        sequences = {}
        try:
            for record in SeqIO.parse(str(filepath), "fasta"):
                # Extract gene name from header (first word after >)
                gene_id = record.id.split()[0]
                sequence = str(record.seq).upper().replace("*", "")  # Remove stop codons
                sequences[gene_id] = sequence
        except Exception as e:
            # Log error but continue - some files may be missing
            pass
        return sequences
    
    def get_v_genes(self, chain_type: str) -> Dict[str, str]:
        """
        Get V gene sequences for a chain type.
        
        Args:
            chain_type: One of 'alpha', 'beta', 'gamma', 'delta'
            
        Returns:
            Dictionary of V gene sequences
        """
        if chain_type not in CHAIN_TO_GENES:
            return {}
        
        prefix = CHAIN_TO_GENES[chain_type]["v_prefix"]
        return self.v_genes.get(prefix, {})
    
    def get_j_genes(self, chain_type: str) -> Dict[str, str]:
        """
        Get J gene sequences for a chain type.
        
        Args:
            chain_type: One of 'alpha', 'beta', 'gamma', 'delta'
            
        Returns:
            Dictionary of J gene sequences
        """
        if chain_type not in CHAIN_TO_GENES:
            return {}
        
        prefix = CHAIN_TO_GENES[chain_type]["j_prefix"]
        return self.j_genes.get(prefix, {})
    
    def get_c_genes_for_chain(self, chain_type: str) -> Dict[str, str]:
        """
        Get relevant C gene sequences for a chain type.
        
        Args:
            chain_type: One of 'alpha', 'beta', 'gamma', 'delta'
            
        Returns:
            Dictionary of C gene sequences
        """
        if chain_type not in CHAIN_TO_GENES:
            return {}
        
        c_file = CHAIN_TO_GENES[chain_type]["c_file"]
        result = {}
        
        if c_file == "TRBC":
            # Include both TRBC1 and TRBC2 for beta chains
            for gene_id, seq in self.c_genes.items():
                if gene_id.startswith("TRBC"):
                    result[gene_id] = seq
        else:
            for gene_id, seq in self.c_genes.items():
                if gene_id.startswith(c_file):
                    result[gene_id] = seq
        
        return result
    
    def get_info(self) -> dict:
        """
        Get metadata about the loaded reference database.
        
        Returns:
            Dictionary with counts and source information
        """
        v_count = sum(len(genes) for genes in self.v_genes.values())
        j_count = sum(len(genes) for genes in self.j_genes.values())
        c_count = len(self.c_genes)
        
        return {
            "source": "IMGT/GENE-DB (exemplar sequences)",
            "v_gene_count": v_count,
            "j_gene_count": j_count,
            "c_gene_count": c_count,
            "germline_dir": str(self.germline_dir),
        }


# Global singleton instance - initialized on first use
_reference_db: Optional[ReferenceDB] = None


def get_reference_db() -> ReferenceDB:
    """
    Get or create the global reference database instance.
    
    This function ensures the database is only loaded once (on cold start
    in serverless environments) and reused thereafter.
    
    Returns:
        ReferenceDB instance
    """
    global _reference_db
    if _reference_db is None:
        _reference_db = ReferenceDB()
    return _reference_db
