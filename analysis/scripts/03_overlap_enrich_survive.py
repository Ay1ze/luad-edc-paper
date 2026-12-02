#!/usr/bin/env python3
"""EDC∩LUAD-DEG overlap, enrichment, and OS survival validation.
No fabricated statistics — all numbers written to results/.
Two-sample MR is performed separately in 06_mr_eqtl_lung.py (eQTLGen → FinnGen).
"""
from __future__ import annotations
import json, warnings
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import hypergeom, fisher_exact
from statsmodels.stats.multitest import multipletests
import gseapy as gp
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "analysis" / "results"
DATA = ROOT / "analysis" / "data"
FIG = ROOT / "figures"
TAB = ROOT / "tables"
for p in (FIG, TAB, RES):
    p.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({"font.size": 10, "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight"})

# ---------- Load ----------
ixn = pd.read_csv(RES / "edc_human_interactions.tsv", sep="\t")
gene_edc = pd.read_csv(RES / "edc_gene_universe.tsv", sep="\t")
deg_all = pd.read_csv(RES / "luad_deg_all.tsv", sep="\t")
deg = pd.read_csv(RES / "luad_deg_sig.tsv", sep="\t")
surv = pd.read_csv(DATA / "LUAD_survival.txt", sep="\t")
expr = pd.read_csv(DATA / "HiSeqV2.gz", sep="\t", compression="gzip", index_col=0)

# Expression-modulating interactions only (increases/decreases^expression)
mask_expr = ixn["InteractionActions"].fillna("").str.contains(r"expression", case=False, regex=True)
ixn_expr = ixn.loc[mask_expr].copy()
gene_edc_expr = (
    ixn_expr.groupby("GeneSymbol")["EDC"]
    .agg(lambda x: sorted(set(x)))
    .reset_index()
)
gene_edc_expr["n_EDCs"] = gene_edc_expr["EDC"].apply(len)
gene_edc_expr["EDCs"] = gene_edc_expr["EDC"].apply(lambda x: ";".join(x))
gene_edc_expr = gene_edc_expr.drop(columns=["EDC"])

# Primary EDC gene set: genes with expression-related curated interactions to >=3 selected EDCs
MIN_EDC = 3
edc_core = set(gene_edc_expr.loc[gene_edc_expr["n_EDCs"] >= MIN_EDC, "GeneSymbol"])
# Sensitivity: any curated human ixn to >=3 EDCs (not only expression)
edc_broad = set(gene_edc.loc[gene_edc["n_EDCs"] >= MIN_EDC, "GeneSymbol"])

deg_genes = set(deg["GeneSymbol"])
bg_genes = set(deg_all["GeneSymbol"])  # tested transcriptome background

overlap = sorted(edc_core & deg_genes)
overlap_broad = sorted(edc_broad & deg_genes)

# Hypergeometric enrichment of EDC-core among DEGs
# Population = genes tested in DEG that are also in CTD human curated for any of our EDCs OR all tested genes
# Standard: N = |bg|, K = |edc_core ∩ bg|, n = |DEG|, k = |overlap|
edc_core_bg = edc_core & bg_genes
N = len(bg_genes)
K = len(edc_core_bg)
n = len(deg_genes)
k = len(set(overlap))
# P(X>=k)
pval_hyper = hypergeom.sf(k - 1, N, K, n) if k > 0 else 1.0
# Also Fisher 2x2
table = np.array([
    [k, n - k],
    [K - k, N - K - (n - k)],
])
odds, p_fisher = fisher_exact(table, alternative="greater")

overlap_df = deg[deg["GeneSymbol"].isin(overlap)].merge(
    gene_edc_expr[["GeneSymbol", "n_EDCs", "EDCs"]], on="GeneSymbol", how="left"
)
overlap_df = overlap_df.sort_values(["n_EDCs", "FDR"], ascending=[False, True])
overlap_df.to_csv(RES / "edc_deg_overlap.tsv", sep="\t", index=False)
overlap_df.to_csv(TAB / "Table1_EDC_DEG_overlap.tsv", sep="\t", index=False)

overlap_stats = {
    "edc_definition": f"genes with CTD curated human InteractionActions containing 'expression' to >= {MIN_EDC} of the 13 EDCs",
    "n_edc_core": len(edc_core),
    "n_edc_core_in_bg": K,
    "n_DEG": n,
    "n_overlap": k,
    "n_overlap_up": int((overlap_df["direction"] == "up").sum()),
    "n_overlap_down": int((overlap_df["direction"] == "down").sum()),
    "hypergeometric": {"N": N, "K": K, "n": n, "k": k, "pval": float(pval_hyper)},
    "fisher_exact_greater": {"odds_ratio": float(odds), "pval": float(p_fisher)},
    "sensitivity_broad_ge3_any_ixn": {
        "n_edc_broad": len(edc_broad),
        "n_overlap_broad": len(set(overlap_broad)),
    },
    "MR_status": "Performed separately in 06_mr_eqtl_lung.py (Python IVW/Wald; eQTLGen blood cis-eQTL → FinnGen R9 lung cancer). See analysis/results/mr_summary.json.",
}
with open(RES / "overlap_stats.json", "w") as f:
    json.dump(overlap_stats, f, indent=2)
print("OVERLAP", json.dumps(overlap_stats, indent=2))

# ---------- Enrichment (GO_BP, KEGG) via gseapy Enrichr ----------
enr_frames = []
for lib in ["GO_Biological_Process_2023", "KEGG_2021_Human", "Reactome_2022"]:
    try:
        enr = gp.enrichr(gene_list=overlap, gene_sets=lib, organism="Human", outdir=None, verbose=False)
        edf = enr.results.copy()
        edf["Library"] = lib
        enr_frames.append(edf)
        print(lib, "terms", len(edf), "sig_adjP<0.05", int((edf["Adjusted P-value"] < 0.05).sum()))
    except Exception as e:
        print("ENRICHR_FAIL", lib, type(e).__name__, e)

if enr_frames:
    enr_all = pd.concat(enr_frames, ignore_index=True)
    enr_all.to_csv(RES / "enrichment_all.tsv", sep="\t", index=False)
    enr_sig = enr_all[enr_all["Adjusted P-value"] < 0.05].sort_values("Adjusted P-value")
    enr_sig.to_csv(TAB / "Table2_enrichment_sig.tsv", sep="\t", index=False)
else:
    enr_all = pd.DataFrame()
    enr_sig = pd.DataFrame()

# ---------- Figures: volcano, overlap bar, enrichment ----------
# Fig1 volcano
fig, ax = plt.subplots(figsize=(7, 5.5))
x = deg_all["log2FC"].values
y = -np.log10(deg_all["FDR"].clip(lower=1e-300))
sig = deg_all["significant"].values
ax.scatter(x[~sig], y[~sig], s=3, c="#b0b0b0", alpha=0.4, rasterized=True, label="NS")
ax.scatter(x[sig & (deg_all["log2FC"]>0)], y[sig & (deg_all["log2FC"]>0)], s=4, c="#d62728", alpha=0.5, rasterized=True, label="Up DEG")
ax.scatter(x[sig & (deg_all["log2FC"]<0)], y[sig & (deg_all["log2FC"]<0)], s=4, c="#1f77b4", alpha=0.5, rasterized=True, label="Down DEG")
# highlight overlap
ov = deg_all[deg_all["GeneSymbol"].isin(overlap)]
ax.scatter(ov["log2FC"], -np.log10(ov["FDR"].clip(lower=1e-300)), s=18, facecolors="none", edgecolors="#222222", linewidths=0.6, label=f"EDC∩DEG (n={len(overlap)})")
ax.axvline(1, ls="--", c="k", lw=0.6)
ax.axvline(-1, ls="--", c="k", lw=0.6)
ax.axhline(-np.log10(0.05), ls="--", c="k", lw=0.6)
ax.set_xlabel("log2FC (tumor − normal)")
ax.set_ylabel("−log10(FDR)")
ax.set_title("TCGA-LUAD differential expression")
ax.legend(markerscale=2, frameon=False, fontsize=8)
fig.savefig(FIG / "Fig1_volcano_LUAD.png")
fig.savefig(FIG / "Fig1_volcano_LUAD.pdf")
plt.close()

# Fig2: combined panels — (A) genes per EDC among overlap; (B) n_EDCs distribution
edc_counts = Counter()
for eds in overlap_df["EDCs"].dropna():
    for e in str(eds).split(";"):
        edc_counts[e] += 1
edc_order = ["BPA","BPS","BPF","DEHP","DBP","DINP","PCB-153","TCDD","DDT","DDE","chlorpyrifos","BDE-47","PFOS"]
counts = [edc_counts.get(e, 0) for e in edc_order]
pd.DataFrame({"EDC": edc_order, "n_overlap_genes": counts}).to_csv(TAB / "TableS_overlap_by_EDC.tsv", sep="\t", index=False)

fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4), gridspec_kw={"width_ratios": [1.65, 1]})
ax_a, ax_b = axes
sns.barplot(x=edc_order, y=counts, ax=ax_a, color="#4c72b0")
ax_a.set_ylabel("Overlap genes linked to EDC")
ax_a.set_xlabel("EDC")
ax_a.set_title(f"EDC membership within overlap set (n={len(overlap)}; multi-count allowed)", fontsize=9)
ax_a.tick_params(axis="x", rotation=45)
for label in ax_a.get_xticklabels():
    label.set_ha("right")
ax_a.text(-0.08, 1.12, "A", transform=ax_a.transAxes, fontweight="bold", fontsize=13, va="top")

vc = overlap_df["n_EDCs"].value_counts().sort_index()
ax_b.bar(vc.index.astype(str), vc.values, color="#55a868")
ax_b.set_xlabel(f"Number of EDCs with expression interaction (≥{MIN_EDC} required)")
ax_b.set_ylabel("Number of overlap genes")
ax_b.set_title("Multi-EDC support for overlap genes", fontsize=9)
ax_b.text(-0.12, 1.12, "B", transform=ax_b.transAxes, fontweight="bold", fontsize=13, va="top")
fig.tight_layout()
fig.savefig(FIG / "Fig2_overlap_by_EDC.png")
fig.savefig(FIG / "Fig2_overlap_by_EDC.pdf")
plt.close()

# Fig3 enrichment top terms
if len(enr_sig):
    plot_df = enr_sig.head(20).copy()
    plot_df["TermShort"] = plot_df["Term"].str.replace(r"\(GO:\d+\)", "", regex=True).str.replace(r"Homo sapiens R-HSA-\d+", "", regex=True).str.strip()
    plot_df["TermShort"] = plot_df["TermShort"].str.slice(0, 70)
    plot_df["neglog10_adjP"] = -np.log10(plot_df["Adjusted P-value"].clip(lower=1e-300))
    fig, ax = plt.subplots(figsize=(8, 6))
    sns.barplot(data=plot_df, y="TermShort", x="neglog10_adjP", hue="Library", dodge=False, ax=ax)
    ax.set_xlabel("−log10(adjusted P)")
    ax.set_ylabel("")
    ax.set_title("Enrichment of EDC∩LUAD-DEG genes (Enrichr)")
    ax.legend(fontsize=7, frameon=False)
    fig.savefig(FIG / "Fig3_enrichment.png")
    fig.savefig(FIG / "Fig3_enrichment.pdf")
    plt.close()

# ---------- Survival on tumor samples ----------
# Use primary tumor samples in survival file (ending with -01)
surv_t = surv[surv["sample"].astype(str).str.endswith("-01")].copy()
surv_t["sample_full"] = surv_t["sample"].astype(str)  # already TCGA-XX-XXXX-01 style without vial sometimes
# HiSeq columns are like TCGA-69-7978-01
# Align: survival sample may be TCGA-05-4244-01 ; expression same
common_samples = [s for s in surv_t["sample"].tolist() if s in expr.columns]
print("survival tumor samples with expr", len(common_samples))
surv_t = surv_t[surv_t["sample"].isin(common_samples)].drop_duplicates("sample")
# OS
surv_t = surv_t.dropna(subset=["OS", "OS.time"])
surv_t["OS"] = surv_t["OS"].astype(int)
surv_t["OS.time"] = surv_t["OS.time"].astype(float)
surv_t = surv_t[surv_t["OS.time"] > 0]

# Candidate hub genes: top by n_EDCs then |log2FC|, prefer protein-coding-looking symbols, limit for multiple testing
cands = overlap_df.sort_values(["n_EDCs", "FDR"], ascending=[False, True]).head(40)["GeneSymbol"].tolist()
# Keep those present in expression matrix
cands = [g for g in cands if g in expr.index]
print("survival candidates", len(cands))

surv_rows = []
for g in cands:
    vals = expr.loc[g, surv_t["sample"]].astype(float)
    med = vals.median()
    high = vals >= med
    low = ~high
    # need both groups non-empty
    if high.sum() < 10 or low.sum() < 10:
        continue
    T_high = surv_t.loc[high.values, "OS.time"]
    E_high = surv_t.loc[high.values, "OS"]
    T_low = surv_t.loc[low.values, "OS.time"]
    E_low = surv_t.loc[low.values, "OS"]
    lr = logrank_test(T_high, T_low, event_observed_A=E_high, event_observed_B=E_low)
    # univariate Cox: expression continuous
    df_cox = pd.DataFrame({
        "T": surv_t["OS.time"].values,
        "E": surv_t["OS"].values,
        "expr": vals.values,
    })
    cph = CoxPHFitter()
    try:
        cph.fit(df_cox, duration_col="T", event_col="E")
        hr = float(cph.hazard_ratios_["expr"])
        cox_p = float(cph.summary.loc["expr", "p"])
        hr_lo = float(np.exp(cph.confidence_intervals_.loc["expr"].iloc[0]))
        hr_hi = float(np.exp(cph.confidence_intervals_.loc["expr"].iloc[1]))
    except Exception:
        hr = cox_p = hr_lo = hr_hi = np.nan
    surv_rows.append({
        "GeneSymbol": g,
        "n_patients": int(len(surv_t)),
        "median_expr": float(med),
        "n_high": int(high.sum()),
        "n_low": int(low.sum()),
        "logrank_p": float(lr.p_value),
        "cox_HR_per_unit_log2expr": hr,
        "cox_HR_CI95_low": hr_lo,
        "cox_HR_CI95_high": hr_hi,
        "cox_p": cox_p,
        "direction_DEG": overlap_df.set_index("GeneSymbol").loc[g, "direction"],
        "log2FC": float(overlap_df.set_index("GeneSymbol").loc[g, "log2FC"]),
        "n_EDCs": int(overlap_df.set_index("GeneSymbol").loc[g, "n_EDCs"]),
    })

surv_res = pd.DataFrame(surv_rows)
if len(surv_res):
    _, fdr_lr, _, _ = multipletests(surv_res["logrank_p"].values, method="fdr_bh")
    surv_res["logrank_FDR"] = fdr_lr
    _, fdr_cox, _, _ = multipletests(surv_res["cox_p"].fillna(1).values, method="fdr_bh")
    surv_res["cox_FDR"] = fdr_cox
    surv_res = surv_res.sort_values("logrank_p")
    surv_res.to_csv(RES / "survival_candidates.tsv", sep="\t", index=False)
    surv_res.to_csv(TAB / "Table3_survival.tsv", sep="\t", index=False)

    # Plot KM for all OS FDR<0.05 genes (expect 6: CCNA2, CDK1, SLC2A1, DLGAP5, RRM2, LDHA)
    top = surv_res.loc[surv_res["logrank_FDR"] < 0.05, "GeneSymbol"].tolist()
    if not top:
        top = surv_res.head(6)["GeneSymbol"].tolist()
    nrows, ncols = (2, 3) if len(top) <= 6 else (3, 3)
    fig, axes = plt.subplots(nrows, ncols, figsize=(12, 7.2))
    axes = axes.ravel()
    for i, ax in enumerate(axes):
        if i >= len(top):
            ax.axis("off")
            continue
        g = top[i]
        vals = expr.loc[g, surv_t["sample"]].astype(float)
        med = vals.median()
        high = vals >= med
        kmf = KaplanMeierFitter()
        kmf.fit(surv_t.loc[high.values, "OS.time"], surv_t.loc[high.values, "OS"], label=f"{g} high")
        kmf.plot_survival_function(ax=ax, ci_show=False)
        kmf.fit(surv_t.loc[~high.values, "OS.time"], surv_t.loc[~high.values, "OS"], label=f"{g} low")
        kmf.plot_survival_function(ax=ax, ci_show=False)
        p = float(surv_res.set_index("GeneSymbol").loc[g, "logrank_p"])
        fdrv = float(surv_res.set_index("GeneSymbol").loc[g, "logrank_FDR"])
        ax.set_title(f"{g} (p={p:.2e}; FDR={fdrv:.2e})", fontsize=9)
        ax.set_xlabel("OS time (days)")
        ax.set_ylabel("Survival probability")
        ax.legend(fontsize=7, loc="best")
    fig.suptitle(f"TCGA-LUAD OS by median expression split — OS FDR genes (n={len(surv_t)})", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG / "Fig4_KM_top_genes.png")
    fig.savefig(FIG / "Fig4_KM_top_genes.pdf")
    plt.close()

# Save core gene list provenance
gene_edc_expr[gene_edc_expr["n_EDCs"] >= MIN_EDC].to_csv(RES / "edc_core_genes_ge3_expression.tsv", sep="\t", index=False)

meta = {
    "software": {
        "python": "3.13.5",
        "pandas": pd.__version__,
        "numpy": np.__version__,
        "scipy": __import__("scipy").__version__,
        "statsmodels": __import__("statsmodels").__version__,
        "gseapy": gp.__version__,
        "lifelines": __import__("lifelines").__version__,
        "matplotlib": matplotlib.__version__,
        "seaborn": sns.__version__,
    },
    "data_accessions_urls": {
        "CTD_chem_gene_ixns": "https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz",
        "CTD_report_created": "Thu Oct 29 12:43:06 EDT 2026",
        "TCGA_LUAD_HiSeqV2": "https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap/HiSeqV2.gz",
        "TCGA_LUAD_survival": "https://tcga.xenahubs.net/download/survival/LUAD_survival.txt",
        "TCGA_LUAD_clinicalMatrix": "https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap/LUAD_clinicalMatrix",
        "cohort": "TCGA-LUAD",
    },
    "overlap_stats": overlap_stats,
    "survival_n_patients_used": int(len(surv_t)),
    "n_survival_genes_tested": int(len(surv_res)) if len(surv_res) else 0,
    "n_enrichment_sig_terms": int(len(enr_sig)),
}
with open(RES / "analysis_provenance.json", "w") as f:
    json.dump(meta, f, indent=2)
print("DONE provenance written")
print(surv_res.head(10).to_string(index=False) if len(surv_res) else "no surv")
