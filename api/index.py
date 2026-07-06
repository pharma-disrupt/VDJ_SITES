"""
FastAPI serverless handler for TCR Germline Gene Mapper.

This module provides the API endpoints for the Vercel serverless function.
"""

from fastapi import FastAPI, UploadFile, File, Form, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, HTMLResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel
from typing import Optional, Dict, Any, List
import json
import os

from mangum import Mangum
from tcr_mapper import (
    process_tcr_input,
    get_processing_info,
    detect_file_type,
    FileType,
)

app = FastAPI(title="TCR Germline Gene Mapper API")

# Enable CORS for frontend access
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],  # Configure appropriately for production
    allow_methods=["*"],
    allow_headers=["*"],
)

# Serve static files from public directory (but not /api routes)
public_dir = os.path.join(os.path.dirname(os.path.dirname(__file__)), "public")
if os.path.exists(public_dir):
    app.mount("/public", StaticFiles(directory=public_dir, html=True), name="static")


class ProcessOptions(BaseModel):
    """Options for processing a TCR file."""
    file_type: Optional[str] = None
    molecule_type: Optional[str] = None
    tcr_chains: Optional[List[str]] = None


@app.get("/api/health")
async def health_check():
    """Liveness check endpoint."""
    return {"status": "healthy", "service": "tcr-gene-mapper"}


@app.get("/api/reference-info")
async def reference_info():
    """Get metadata about the reference database."""
    try:
        info = get_processing_info()
        return JSONResponse(content=info)
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))


@app.post("/api/upload")
async def upload_file(file: UploadFile = File(...)):
    """
    Upload a file and get back detected type information.
    
    This endpoint performs initial file type detection so the frontend
    can confirm/correct the detection before full processing.
    """
    try:
        content = await file.read()
        
        if not content:
            raise HTTPException(status_code=400, detail="Empty file uploaded")
        
        # Detect file type
        file_type, molecule_type = detect_file_type(content, file.filename)
        
        return {
            "filename": file.filename,
            "size_bytes": len(content),
            "detected_file_type": file_type.value,
            "detected_molecule_type": molecule_type,
            "message": "File type detected. Please confirm and submit for processing.",
        }
        
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Upload failed: {str(e)}")


@app.post("/api/process")
async def process_file(
    file: UploadFile = File(...),
    file_type: Optional[str] = Form(None),
    molecule_type: Optional[str] = Form(None),
    tcr_chains: Optional[str] = Form(None),
):
    """
    Process a TCR file and return germline gene assignments.
    
    Args:
        file: The uploaded file (PDB, mmCIF, or FASTA)
        file_type: Override auto-detected file type ('pdb', 'mmcif', 'fasta')
        molecule_type: For PDB, specify 'tcr_only' or 'pmhc_complex'
        tcr_chains: Comma-separated list of chain IDs for pMHC-TCR complexes
        
    Returns:
        Processing results with V/D/J/C gene assignments and CDR3 sequences
    """
    try:
        content = await file.read()
        
        if not content:
            raise HTTPException(status_code=400, detail="Empty file uploaded")
        
        # Parse tcr_chains if provided
        chains_list = None
        if tcr_chains:
            chains_list = [c.strip() for c in tcr_chains.split(",") if c.strip()]
        
        # Process the file
        result = process_tcr_input(
            content=content,
            filename=file.filename,
            file_type_override=file_type,
            molecule_type=molecule_type,
            tcr_chains=chains_list,
        )
        
        # Convert to serializable format
        response = {
            "file_type": result.file_type,
            "molecule_type": result.molecule_type,
            "warnings": result.warnings,
            "chains": [],
        }
        
        for chain_result in result.chains:
            chain_data = {
                "chain_id": chain_result.chain_id,
                "chain_type": chain_result.chain_type,
                "v_gene": chain_result.v_gene,
                "v_allele": chain_result.v_allele,
                "v_identity_pct": chain_result.v_identity_pct,
                "j_gene": chain_result.j_gene,
                "j_allele": chain_result.j_allele,
                "j_identity_pct": chain_result.j_identity_pct,
                "d_gene": chain_result.d_gene,
                "d_confidence": chain_result.d_confidence,
                "c_gene": chain_result.c_gene,
                "cdr3_sequence": chain_result.cdr3_sequence,
                "notes": chain_result.notes,
            }
            response["chains"].append(chain_data)
        
        return JSONResponse(content=response)
        
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Processing failed: {str(e)}")


@app.post("/api/process-json")
async def process_file_json(
    file: UploadFile = File(...),
    options: str = Form("{}"),
):
    """
    Process a TCR file with JSON-encoded options.
    
    Alternative endpoint that accepts all options as a JSON string.
    
    Args:
        file: The uploaded file
        options: JSON string with keys: file_type, molecule_type, tcr_chains
        
    Returns:
        Processing results
    """
    try:
        content = await file.read()
        
        if not content:
            raise HTTPException(status_code=400, detail="Empty file uploaded")
        
        # Parse options
        try:
            opts = json.loads(options)
        except json.JSONDecodeError:
            raise HTTPException(status_code=400, detail="Invalid JSON in options")
        
        # Process the file
        result = process_tcr_input(
            content=content,
            filename=file.filename,
            file_type_override=opts.get("file_type"),
            molecule_type=opts.get("molecule_type"),
            tcr_chains=opts.get("tcr_chains"),
        )
        
        # Convert to serializable format
        response = {
            "file_type": result.file_type,
            "molecule_type": result.molecule_type,
            "warnings": result.warnings,
            "chains": [],
        }
        
        for chain_result in result.chains:
            chain_data = {
                "chain_id": chain_result.chain_id,
                "chain_type": chain_result.chain_type,
                "v_gene": chain_result.v_gene,
                "v_allele": chain_result.v_allele,
                "v_identity_pct": chain_result.v_identity_pct,
                "j_gene": chain_result.j_gene,
                "j_allele": chain_result.j_allele,
                "j_identity_pct": chain_result.j_identity_pct,
                "d_gene": chain_result.d_gene,
                "d_confidence": chain_result.d_confidence,
                "c_gene": chain_result.c_gene,
                "cdr3_sequence": chain_result.cdr3_sequence,
                "notes": chain_result.notes,
            }
            response["chains"].append(chain_data)
        
        return JSONResponse(content=response)
        
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Processing failed: {str(e)}")


# Wrap FastAPI app for Vercel Serverless / AWS Lambda
handler = Mangum(app)
