#!/usr/bin/env python3
"""Differential expression: TCGA-LUAD tumor (01) vs solid tissue normal (11).
Expression: UCSC Xena TCGA Hub HiSeqV2 (IlluminaHiSeq pancan normalized), log2(norm_count+1).
URL: https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap/HiSeqV2.gz
Method: Welch t-test per gene; BH-FDR; DEG: |log2FC|>=1 and FDR<0.05
where log2FC = mean(tumor) - mean(normal) on the already log2-scaled matrix
(so reported as difference of means of log2 expression; equivalently approx log2 fold-change of geometric means).
"""
from __future__ import annotations
import gzip, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA = Path(__file__).resolve().parents[1] / "data"
OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(parents=True, exist_ok=True)

print("Loading HiSeqV2...")
# File is gene x sample, first col = gene symbol
expr = pd.read_csv(DATA / "HiSeqV2.gz", sep="\t", compression="gzip", index_col=0)
print("matrix", expr.shape)

# Sample type from barcode: positions 14-15 (0-index 13:15) after TCGA-XX-XXXX-
# Format: TCGA-69-7978-01
def sample_type(s: str) -> str:
    parts = s.split("-")
    if len(parts) < 4:
        return "unknown"
    code = parts[3][:2]
    return code

types = pd.Series({c: sample_type(c) for c in expr.columns})
tumor = types[types == "01"].index.tolist()
normal = types[types == "11"].index.tolist()
print("tumor_01", len(tumor), "normal_11", len(normal), "other", int((~types.isin(["01","11"])).sum()))

# Drop genes with near-zero variance across used samples
use = tumor + normal
mat = expr[use].astype(float)
# Remove genes all-zero
keep = (mat.sum(axis=1) > 0)
mat = mat.loc[keep]
print("genes_nonzero", mat.shape[0])

t_vals = []
p_vals = []
mean_t = []
mean_n = []
genes = mat.index.tolist()
Xt = mat[tumor].to_numpy()
Xn = mat[normal].to_numpy()
# vectorized Welch
nt = Xt.shape[1]
nn = Xn.shape[1]
mt = Xt.mean(axis=1)
mn = Xn.mean(axis=1)
vt = Xt.var(axis=1, ddof=1)
vn = Xn.var(axis=1, ddof=1)
se = np.sqrt(vt/nt + vn/nn)
# avoid div0
with np.errstate(divide="ignore", invalid="ignore"):
    tstat = (mt - mn) / se
    # Welch-Satterthwaite df
    df = (vt/nt + vn/nn)**2 / ((vt/nt)**2/(nt-1) + (vn/nn)**2/(nn-1))
    p = 2 * stats.t.sf(np.abs(tstat), df)

res = pd.DataFrame({
    "GeneSymbol": genes,
    "mean_tumor": mt,
    "mean_normal": mn,
    "log2FC": mt - mn,
    "t": tstat,
    "df": df,
    "pvalue": p,
})
res = res.replace([np.inf, -np.inf], np.nan).dropna(subset=["pvalue"])
rej, fdr, _, _ = multipletests(res["pvalue"].values, method="fdr_bh")
res["FDR"] = fdr
res["significant"] = (res["FDR"] < 0.05) & (res["log2FC"].abs() >= 1.0)
res["direction"] = np.where(res["log2FC"] > 0, "up", "down")
res = res.sort_values(["significant", "FDR", "log2FC"], ascending=[False, True, False])
res.to_csv(OUT / "luad_deg_all.tsv", sep="\t", index=False)
deg = res[res["significant"]].copy()
deg.to_csv(OUT / "luad_deg_sig.tsv", sep="\t", index=False)

summary = {
    "expression_source": "UCSC Xena TCGA Hub HiSeqV2 (IlluminaHiSeq pancan normalized)",
    "expression_url": "https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap/HiSeqV2.gz",
    "n_genes_in_matrix": int(expr.shape[0]),
    "n_samples_in_matrix": int(expr.shape[1]),
    "n_tumor_01": len(tumor),
    "n_normal_11": len(normal),
    "test": "Welch two-sample t-test (two-sided)",
    "multiple_testing": "Benjamini-Hochberg FDR",
    "deg_thresholds": {"abs_log2FC": 1.0, "FDR": 0.05},
    "n_genes_tested": int(len(res)),
    "n_DEG": int(len(deg)),
    "n_up": int((deg["direction"]=="up").sum()),
    "n_down": int((deg["direction"]=="down").sum()),
}
with open(OUT / "deg_summary.json", "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
print(deg.head(10)[["GeneSymbol","log2FC","FDR","direction"]].to_string(index=False))
