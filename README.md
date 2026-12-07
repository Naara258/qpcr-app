# qpcr-app

## Use it with your own data
 
### Web app
Run locally:
 
```bash
pip install -r requirements.txt
streamlit run app.py
```
 
> Do not upload confidential or unpublished data to a public deployment.
 
### Input formats
 
**ΔΔCt** (long format, one row per well and gene):
 
| group   | replicate | gene   | ct    |
|---------|-----------|--------|-------|
| control | 1         | 18S    | 14.52 |
| control | 1         | TARGET | 24.10 |
| treated | 1         | TARGET | 22.05 |
 
- `group`: experimental group (one must be the control).
- `replicate`: biological replicate ID within the group.
- `gene`: reference and target genes, each present for every replicate.
- `ct`: Ct value. Empty or non-numeric values (e.g. "Undetermined") are dropped.
- Technical replicates with the same group/replicate/gene are averaged.
 
**Standard curve**: columns `log10_quantity`, `ct` (at least 3 dilution points).
 
Example files are available from the download buttons in the app.
 
> The example data are simulated for practice.
