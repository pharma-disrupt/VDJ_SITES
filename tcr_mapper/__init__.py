"""
TCR Germline Gene Mapper - Core Processing Package

This package provides functions for:
- Detecting file types (PDB, mmCIF, FASTA)
- Parsing PDB and FASTA files to extract TCR sequences
- Mapping TCR sequences to germline V, D, J, C genes
- Extracting CDR3 regions
"""

from .models import TCRChainInput, GeneCallResult, ProcessedTCR
from .reference_db import ReferenceDB, get_reference_db
from .file_detect import detect_file_type, FileType
from .fasta_parser import parse_fasta
from .pdb_parser import parse_pdb_tcr_only, parse_pdb_pmhc_complex
from .gene_mapper import GeneMapper, map_chain_to_germline
from .pipeline import process_tcr_input, get_processing_info

__version__ = "0.1.0"
__all__ = [
    "TCRChainInput",
    "GeneCallResult", 
    "ProcessedTCR",
    "ReferenceDB",
    "get_reference_db",
    "detect_file_type",
    "FileType",
    "parse_fasta",
    "parse_pdb_tcr_only",
    "parse_pdb_pmhc_complex",
    "GeneMapper",
    "map_chain_to_germline",
    "process_tcr_input",
    "get_processing_info",
]
