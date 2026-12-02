# Analysis pipeline

Scripts and numeric outputs for the LUAD × EDC public-data analysis. Download source data into `data/` first; see the top-level README for URLs.

## Run order

From the repository root:

```bash
python3 -m venv .venv && .venv/bin/pip install -r analysis/requirements.txt
# download public data into analysis/data/ (and analysis/data/geo/) as described in the root README
bash analysis/scripts/00_run_all.sh
```

Individual steps:

1. `01_edc_genes_from_ctd.py` — CTD EDC gene sets
2. `02_deg_tcga_luad.py` — TCGA-LUAD differential expression
3. `03_overlap_enrich_survive.py` — overlap, enrichment, survival candidates
4. `04_enrichment_and_strict.py` — strict ≥5-EDC enrichment
5. `06_mr_eqtl_lung.py` — Mendelian randomization (Python IVW/Wald)
6. `07_independent_geo_validation.py` — independent GEO validation

## Outputs

- `analysis/results/` — discovery results and `validation/` subdirectory
- `figures/` — discovery figures (copied at the repository root)
- `tables/` — TSV tables

Precomputed results in this repository correspond to a run completed in November 2026 (Asia/Shanghai). Re-running the scripts after downloading the source data should regenerate the same tables and figures, allowing for differences in package versions.
