# TCR Germline Gene Mapper

A serverless web application for mapping T-cell receptor (TCR) sequences to their germline V, D, J, and C genes. Deployable 100% free on Vercel.

## Features

- **Multiple Input Formats**: Accepts PDB structures, mmCIF files, and FASTA sequences
- **Smart Detection**: Automatically detects file type and molecule content
- **Germline Gene Assignment**: Maps sequences to IMGT germline V, J, and C genes using Biopython's PairwiseAligner
- **CDR3 Extraction**: Identifies and extracts the CDR3 region from conserved cysteine to FGXG motif
- **Serverless Architecture**: No backend servers required, runs on Vercel's free tier

## Local Development

```bash
# Install dependencies
pip install -r requirements.txt

# The germline reference database is already included in data/germline/
# If you need to rebuild it:
python scripts/build_germline_db.py

# Test locally with Python
python -m uvicorn api.index:app --reload

# Or use Vercel CLI for local serverless testing
vercel dev
```

## Deployment to Vercel

### Option 1: GitHub Integration (Recommended)

1. Push this repository to GitHub
2. Go to [vercel.com](https://vercel.com) and sign in
3. Click "New Project" and import your GitHub repository
4. Vercel will auto-detect the Python project
5. Click "Deploy"

### Option 2: Vercel CLI

```bash
# Install Vercel CLI
npm install -g vercel

# Login to Vercel
vercel login

# Deploy
vercel --prod
```

## Project Structure

```
tcr-gene-mapper/
├── api/index.py          # FastAPI app + Mangum handler (Vercel entry point)
├── public/               # Static frontend files
│   ├── index.html
│   ├── app.js
│   └── style.css
├── tcr_mapper/           # Core Python package
│   ├── file_detect.py    # File type detection
│   ├── pdb_parser.py     # PDB/mmCIF structure parsing
│   ├── fasta_parser.py   # FASTA sequence parsing
│   ├── gene_mapper.py    # V/D/J/C gene assignment + CDR3 extraction
│   ├── reference_db.py   # IMGT germline database loader
│   └── pipeline.py       # Main orchestration
├── data/germline/        # IMGT reference FASTA files
├── vercel.json           # Vercel configuration
└── requirements.txt      # Python dependencies
```

## API Endpoints

| Method | Route | Description |
|--------|-------|-------------|
| GET | `/api/health` | Liveness check |
| GET | `/api/reference-info` | Reference database metadata |
| POST | `/api/upload` | Upload file for type detection |
| POST | `/api/process` | Process file and return gene assignments |

## Limitations

- **D gene calls**: Low confidence from protein sequence alone (always labeled as such)
- **PDB gaps**: Missing residues in crystal structures can truncate sequences
- **File size**: Maximum upload size is 4.5MB (Vercel Hobby tier limit)
- **Cold starts**: First request after inactivity may take 2-3 seconds
- **Research use only**: Not for clinical or diagnostic purposes

## Reference Data

The application uses exemplar germline sequences from IMGT/GENE-DB for:
- TRAV, TRBV, TRGV, TRDV (V genes)
- TRAJ, TRBJ, TRGJ, TRDJ (J genes)
- TRAC, TRBC1, TRBC2, TRGC, TRDC (C genes)

## License

MIT License
