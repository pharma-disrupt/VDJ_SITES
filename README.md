# TCR Germline Gene Mapper

A serverless web application for mapping T-cell receptor (TCR) sequences to their germline V, D, J, and C genes. Deployable 100% free on Vercel or Netlify.

## Features

- **Multiple Input Formats**: Accepts PDB structures, mmCIF files, and FASTA sequences
- **Smart Detection**: Automatically detects file type and molecule content
- **Germline Gene Assignment**: Maps sequences to IMGT germline V, J, and C genes
- **CDR3 Extraction**: Identifies and extracts the CDR3 region
- **Serverless Architecture**: No backend servers required

## Local Development

```bash
pip install -r requirements.txt
python scripts/build_germline_db.py
vercel dev  # optional, for local testing
```

## Deployment

1. Push to GitHub
2. Import project in Vercel
3. Deploy

## Limitations

- D gene calls have low confidence from protein sequence alone
- Max file size: 4.5MB
- Research use only, not for clinical purposes

## License

MIT License
