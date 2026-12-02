#!/usr/bin/env python3
"""Re-run Enrichr with organism='human'; also define strict EDC set (>=5 EDCs)."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import hypergeom, fisher_exact
import gseapy as gp

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "analysis" / "results"
FIG = ROOT / "figures"
TAB = ROOT / "tables"

overlap_df = pd.read_csv(RES / "edc_deg_overlap.tsv", sep="\t")
gene_edc_expr = pd.read_csv(RES / "edc_core_genes_ge3_expression.tsv", sep="\t")
# rebuild full expr-support table
ixn = pd.read_csv(RES / "edc_human_interactions.tsv", sep="\t")
mask_expr = ixn["InteractionActions"].fillna("").str.contains("expression", case=False)
ixn_expr = ixn.loc[mask_expr]
gexpr = ixn_expr.groupby("GeneSymbol")["EDC"].agg(lambda x: sorted(set(x))).reset_index()
gexpr["n_EDCs"] = gexpr["EDC"].apply(len)
gexpr["EDCs"] = gexpr["EDC"].apply(lambda x: ";".join(x))
gexpr = gexpr.drop(columns=["EDC"])

deg = pd.read_csv(RES / "luad_deg_sig.tsv", sep="\t")
deg_all = pd.read_csv(RES / "luad_deg_all.tsv", sep="\t")
bg = set(deg_all["GeneSymbol"])
deg_genes = set(deg["GeneSymbol"])

strict = set(gexpr.loc[gexpr["n_EDCs"] >= 5, "GeneSymbol"])
strict_overlap = sorted(strict & deg_genes)
strict_df = deg[deg["GeneSymbol"].isin(strict_overlap)].merge(
    gexpr[["GeneSymbol","n_EDCs","EDCs"]], on="GeneSymbol", how="left"
).sort_values(["n_EDCs","FDR"], ascending=[False, True])
strict_df.to_csv(RES / "edc_deg_overlap_strict_ge5.tsv", sep="\t", index=False)
strict_df.to_csv(TAB / "Table1b_EDC_DEG_overlap_ge5.tsv", sep="\t", index=False)

K = len(strict & bg)
N = len(bg)
n = len(deg_genes)
k = len(set(strict_overlap))
pval = hypergeom.sf(k-1, N, K, n)
table = np.array([[k, n-k],[K-k, N-K-(n-k)]])
odds, p_f = fisher_exact(table, alternative="greater")
strict_stats = {
    "definition": "CTD human expression interactions to >=5 of 13 EDCs ∩ LUAD DEG",
    "n_edc_strict": len(strict),
    "n_edc_strict_in_bg": K,
    "n_DEG": n,
    "n_overlap_strict": k,
    "n_up": int((strict_df.direction=="up").sum()),
    "n_down": int((strict_df.direction=="down").sum()),
    "hypergeometric_pval": float(pval),
    "fisher_OR": float(odds),
    "fisher_pval": float(p_f),
}
with open(RES / "overlap_strict_ge5_stats.json", "w") as f:
    json.dump(strict_stats, f, indent=2)
print("STRICT", json.dumps(strict_stats, indent=2))

# Enrichment on primary overlap (ge3) and strict (ge5)
for label, genes in [("ge3", overlap_df["GeneSymbol"].tolist()), ("ge5", strict_overlap)]:
    frames = []
    for lib in ["GO_Biological_Process_2023", "KEGG_2021_Human", "Reactome_2022"]:
        try:
            enr = gp.enrichr(gene_list=genes, gene_sets=lib, organism="human", outdir=None, verbose=False)
            edf = enr.results.copy()
            edf["Library"] = lib
            frames.append(edf)
            nsig = int((edf["Adjusted P-value"] < 0.05).sum())
            print(label, lib, "rows", len(edf), "sig", nsig)
        except Exception as e:
            print("FAIL", label, lib, e)
    if not frames:
        continue
    all_e = pd.concat(frames, ignore_index=True)
    all_e.to_csv(RES / f"enrichment_{label}_all.tsv", sep="\t", index=False)
    sig = all_e[all_e["Adjusted P-value"] < 0.05].sort_values("Adjusted P-value")
    sig.to_csv(TAB / f"Table2_enrichment_{label}_sig.tsv", sep="\t", index=False)
    # plot top 15
    plot_df = sig.head(15).copy()
    if len(plot_df)==0:
        # take top by p even if none pass 0.05
        plot_df = all_e.sort_values("Adjusted P-value").head(15).copy()
    plot_df["TermShort"] = (
        plot_df["Term"].str.replace(r"\(GO:\d+\)", "", regex=True)
        .str.replace(r"Homo sapiens R-HSA-\d+", "", regex=True)
        .str.replace(r"\s+", " ", regex=True).str.strip().str.slice(0, 65)
    )
    plot_df["neglog10_adjP"] = -np.log10(plot_df["Adjusted P-value"].clip(lower=1e-300))
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    sns.barplot(data=plot_df, y="TermShort", x="neglog10_adjP", hue="Library", dodge=False, ax=ax)
    ax.set_xlabel("−log10(adjusted P)")
    ax.set_ylabel("")
    ax.set_title(f"Enrichment of EDC∩LUAD-DEG ({label}, n={len(genes)})")
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    fig.savefig(FIG / f"Fig3_enrichment_{label}.png")
    fig.savefig(FIG / f"Fig3_enrichment_{label}.pdf")
    plt.close()
    print(label, "top terms:")
    print(plot_df[["TermShort","Adjusted P-value","Library"]].head(8).to_string(index=False))

# Write top hub table for manuscript (strict overlap sorted)
hubs = strict_df.head(30)
hubs.to_csv(TAB / "Table1_top30_strict_overlap.tsv", sep="\t", index=False)
print("top hubs")
print(hubs[["GeneSymbol","log2FC","FDR","direction","n_EDCs"]].head(15).to_string(index=False))
