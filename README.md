# LUAD × EDC public-data analysis

肺腺癌（LUAD）中内分泌干扰物（EDC）相关靶基因的公开数据分析：可复现的 Python 流程、图表与结果表。本仓库不包含稿件全文。

Reproducible Python analysis of endocrine-disrupting chemical (EDC)–related target genes in lung adenocarcinoma (LUAD), using only public datasets (CTD, TCGA-LUAD, and independent GEO cohorts). This repository includes code, figures, and result tables. The manuscript text is not included.

Author: Enze Li ([Ay1ze](https://github.com/Ay1ze))

## Analysis overview

1. From the Comparative Toxicogenomics Database (CTD), collect human expression-target genes for a 13-EDC panel. The primary gene set is genes linked to **≥3** panel EDCs; a strict set uses **≥5**.
2. In TCGA-LUAD, identify differentially expressed genes (tumor vs normal) and test enrichment of the EDC gene sets.
3. Evaluate overall survival for candidate genes, including a pre-specified 6-gene signature: `CCNA2`, `CDK1`, `SLC2A1`, `DLGAP5`, `RRM2`, `LDHA`.
4. Run Mendelian randomization (eQTLGen cis-eQTL → FinnGen R9 lung cancer).
5. Validate in independent GEO cohorts: enrichment in **GSE31210**, overall survival in **GSE68465**, with pre-specified sensitivity analyses in **GSE30219** and **GSE50081**.

This is an observational analysis of public transcriptomic and summary-level genetic data. It does not measure EDC exposure and does not establish causality.

## Repository layout

- `analysis/scripts/` — analysis pipeline (`01`–`04`, `06`, `07`) and `00_run_all.sh`
- `analysis/results/` — numeric outputs, including independent-validation results
- `analysis/results/validation/figures/` — validation figures (PNG/PDF)
- `figures/` — discovery figures from the TCGA analysis (PNG/PDF)
- `tables/` — result tables (TSV)
- `analysis/requirements.txt` — Python dependencies
- Raw source data are **not** committed (see below). A copy of the precomputed results is included so figures can be inspected without re-running the full pipeline.

## Figures

Discovery (TCGA-LUAD):

- `figures/Fig1_volcano_LUAD` — differential expression volcano plot
- `figures/Fig2_overlap_by_EDC` — overlap of DEGs with EDC targets
- `figures/Fig3_enrichment_ge3` / `Fig3_enrichment_ge5` — enrichment summaries
- `figures/Fig4_KM_top_genes` — Kaplan–Meier plots
- `figures/Fig5_mr` — Mendelian randomization summary

Independent validation:

- `analysis/results/validation/figures/figV1_enrichment_OR` — GSE31210 enrichment odds ratios
- `analysis/results/validation/figures/figV2_GSE68465_signature_KM` — primary 6-gene signature overall survival
- Additional sensitivity figures (`figV3`–`figV7`) are in the same folder

## How to run

Python 3.11+ is recommended. From the repository root:

```bash
python3 -m venv .venv
.venv/bin/pip install -r analysis/requirements.txt
```

Download the public source files into `analysis/data/` as described below, then:

```bash
bash analysis/scripts/00_run_all.sh
```

Or run the scripts individually in order: `01_edc_genes_from_ctd.py` → `02_deg_tcga_luad.py` → `03_overlap_enrich_survive.py` → `04_enrichment_and_strict.py` → `06_mr_eqtl_lung.py` → `07_independent_geo_validation.py`.

`07_independent_geo_validation.py` expects GEO series matrices and official GPL annotation files under `analysis/data/geo/` (see the data section).

## Data (not in this repository)

Place downloads under `analysis/data/`. The paths below match what the scripts expect.

| File | Source |
|------|--------|
| `analysis/data/CTD_chem_gene_ixns.tsv.gz` | https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz |
| `analysis/data/CTD_chemicals.tsv.gz` | https://ctdbase.org/reports/CTD_chemicals.tsv.gz |
| `analysis/data/HiSeqV2.gz` | https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap/HiSeqV2.gz |
| `analysis/data/LUAD_survival.txt` | https://tcga.xenahubs.net/download/survival/LUAD_survival.txt |
| `analysis/data/LUAD_clinicalMatrix` | https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap/LUAD_clinicalMatrix |

Independent GEO validation (NCBI GEO FTP):

```bash
mkdir -p analysis/data/geo/gpl
# Series matrices
curl -L -o analysis/data/geo/GSE31210_series_matrix.txt.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE31nnn/GSE31210/matrix/GSE31210_series_matrix.txt.gz
curl -L -o analysis/data/geo/GSE68465_series_matrix.txt.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68465/matrix/GSE68465_series_matrix.txt.gz
curl -L -o analysis/data/geo/GSE30219_series_matrix.txt.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30219/matrix/GSE30219_series_matrix.txt.gz
curl -L -o analysis/data/geo/GSE50081_series_matrix.txt.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50081/matrix/GSE50081_series_matrix.txt.gz
# Official platform annotation
curl -L -o analysis/data/geo/gpl/GPL570.annot.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL5nnn/GPL570/annot/GPL570.annot.gz
curl -L -o analysis/data/geo/gpl/GPL96.annot.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz
```

Mendelian randomization additionally uses public eQTLGen cis-eQTL summary statistics and FinnGen R9 `C3_LUNG_NONSMALL_EXALLC` (optional GTEx Lung via the eQTL Catalogue). See comments in `analysis/scripts/06_mr_eqtl_lung.py`. The short R companion script `06_mr_eqtl_lung.R` is only a note; the primary MR pipeline is the Python script.

## Key definitions

- EDC panel (13): BPA, BPS, BPF, DEHP, DBP, DINP, PCB-153, TCDD, DDT, DDE, chlorpyrifos, BDE-47, PFOS
- Human CTD interactions only (`OrganismID=9606`)
- Primary EDC gene set: `InteractionActions` containing `expression`, linked to ≥3 panel EDCs
- Strict EDC gene set: the same rule with ≥5 panel EDCs
- DEG: tumor (`-01`) vs normal (`-11`), Welch t-test, |log2FC| ≥ 1 and BH-FDR < 0.05
- 6-gene signature: per-gene z-score (population SD) then mean; high = score ≥ median
- GEO probe collapse: official NCBI GPL gene symbol; drop blank, multi-gene, and AFFX probes; keep the highest mean-expression probe in that series' analysis samples

Do not change these definitions after seeing results without documenting the change.

## License

MIT License. See `LICENSE`.
