#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
PY="$ROOT/.venv/bin/python"
"$PY" "$ROOT/analysis/scripts/01_edc_genes_from_ctd.py"
"$PY" "$ROOT/analysis/scripts/02_deg_tcga_luad.py"
"$PY" "$ROOT/analysis/scripts/03_overlap_enrich_survive.py"
"$PY" "$ROOT/analysis/scripts/04_enrichment_and_strict.py"
"$PY" "$ROOT/analysis/scripts/06_mr_eqtl_lung.py"
"$PY" "$ROOT/analysis/scripts/07_independent_geo_validation.py"
echo "DONE. Figures and tables are under figures/, tables/, and analysis/results/."
