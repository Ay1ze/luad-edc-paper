#!/usr/bin/env python3
"""Pre-specified independent GEO validation for the LUAD x EDC manuscript.

Locked design (do not change after seeing p-values):
  validation-and-resubmission-plan.md, confirmed 2026-11-12 (Asia/Shanghai).

Primary tests
  1) GSE31210 (Okayama, GPL570): 226 I-II LUAD vs 20 normal lung.
     Locked >=3-EDC expression gene set vs array-measured background.
     Success: Fisher/hypergeometric OR>1 and p<0.05.
  2) GSE68465 (Director's Challenge / Shedden, GPL96): LUAD overall survival.
     Pre-specified 6-gene signature (per-gene z-score mean; median split).
     Success: high score has worse OS (HR>1) and log-rank or univariate Cox p<0.05.

Sensitivity / secondary (also pre-specified)
  - Same enrichment for the >=5-EDC strict set on GSE31210.
  - Enrichment on GSE30219 ADC 85 vs NTL 14 (not mixed histology).
  - Direction of the 6 OS genes (tumor vs normal) on GSE31210 and GSE30219.
  - Single-gene OS in GSE68465 (BH-FDR across 6 tests; descriptive only).
  - Multivariable Cox in GSE68465: age + sex + stage; optional + smoking.
  - GSE31210 OS and RFS (low events); GEO-recommended exclusion of incomplete
    resection / adjuvant therapy is reported alongside the full 226-tumor set.
  - GSE50081 adenocarcinoma subgroup OS (127 adenocarcinoma + 1
    "NSCLC-favor adenocarcinoma").

Pre-specified methods
  - Official NCBI GPL annot Gene symbol (annot date 09 Aug 2016).
  - Drop probes with blank/"---" symbol, multi-gene symbols (containing "///"),
    or AFFX control IDs. Collapse remaining probes of the same gene by keeping
    the probe with the highest mean expression in that series' analysis samples.
  - DEG: Welch two-sample t-test, |log2FC|>=1, Benjamini-Hochberg FDR<0.05,
    matching the TCGA discovery script. log2FC = mean(tumor)-mean(normal) on
    the log2 scale.
  - Intensity scale (locked from series processing text + observed range,
    not from results): GSE31210 MAS5 and GSE68465 linear intensities are
    log2-transformed; GSE30219 RMA and GSE50081 RMA are already log2.
  - Signature: each of CCNA2, CDK1, SLC2A1, DLGAP5, RRM2, LDHA is z-scored
    (population SD) within the analysis samples, then averaged. High/low
    by median (score >= median = high).
  - Do not use KM-plotter. Do not treat GSE68465 disease_state=Normal
    (Stratagene) as biological normal lung. Do not mix GTEx with TCGA.

Outputs are written under analysis/results/validation/. This script does
not modify the manuscript, submission package, or existing Fig1-5.
"""
from __future__ import annotations

import hashlib
import json
import re
import warnings
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from scipy import stats
from statsmodels.stats.contingency_tables import Table2x2
from statsmodels.stats.multitest import multipletests

TZ = ZoneInfo("Asia/Shanghai")
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "analysis" / "data"
RES_DISC = ROOT / "analysis" / "results"
GEO = DATA / "geo"
GPL_DIR = GEO / "gpl"
OUT = ROOT / "analysis" / "results" / "validation"
FIG = OUT / "figures"
SAMP = OUT / "sample_inclusion"
DEGDIR = OUT / "deg"
SURVDIR = OUT / "survival"
PROV = OUT / "provenance"

# ----- locked discovery definitions -----
OS_GENES = ["CCNA2", "CDK1", "SLC2A1", "DLGAP5", "RRM2", "LDHA"]
MIN_EDC_PRIMARY = 3
MIN_EDC_STRICT = 5
ABS_LOG2FC = 1.0
FDR_CUTOFF = 0.05

# Intensity scale locked a priori from GEO processing text and value ranges.
# GSE31210: "normalized by the MAS5 algorhythm"; values ~0.06-53814, not log2.
# GSE68465: processing points to MAGETAB; values ~0.06-130623, not log2.
# GSE30219: "normalized by Robust Multi-Array average (RMA)"; values ~2.2-14.6.
# GSE50081: "RMA ... transformed in log2 space"; values ~1.75-14.67.
ALREADY_LOG2 = {
    "GSE31210": False,
    "GSE68465": False,
    "GSE30219": True,
    "GSE50081": True,
}

PLATFORM = {
    "GSE31210": "GPL570",
    "GSE68465": "GPL96",
    "GSE30219": "GPL570",
    "GSE50081": "GPL570",
}


def now_iso() -> str:
    return datetime.now(TZ).isoformat(timespec="seconds")


def md5sum(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_dirs() -> None:
    for d in (OUT, FIG, SAMP, DEGDIR, SURVDIR, PROV):
        d.mkdir(parents=True, exist_ok=True)


def to_py(obj):
    if isinstance(obj, dict):
        return {k: to_py(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_py(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        if np.isnan(obj):
            return None
        return float(obj)
    if isinstance(obj, float) and np.isnan(obj):
        return None
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_json(path: Path, obj) -> None:
    path.write_text(json.dumps(to_py(obj), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def is_missing(v) -> bool:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return True
    s = str(v).strip()
    return s.lower() in {"", "--", "na", "n/a", "nan", "null", ".", "unknown", "nd"}

# ----- gene sets (locked CTD definition) -----
def load_gene_sets():
    """Primary set from the locked TSV; strict set rebuilt from the same
    CTD expression-interaction definition (NOT the TCGA-DEG overlap file).
    """
    core_df = pd.read_csv(RES_DISC / "edc_core_genes_ge3_expression.tsv", sep="\t")
    if list(core_df.columns[:3]) != ["GeneSymbol", "n_EDCs", "EDCs"]:
        raise ValueError(f"Unexpected core gene file columns: {core_df.columns.tolist()}")
    if (core_df["n_EDCs"] < MIN_EDC_PRIMARY).any():
        raise ValueError("Core gene file contains genes below the locked >=3 threshold")
    core = set(core_df["GeneSymbol"].astype(str))

    ixn = pd.read_csv(RES_DISC / "edc_human_interactions.tsv", sep="\t")
    mask = ixn["InteractionActions"].fillna("").str.contains("expression", case=False, regex=False)
    expr = ixn.loc[mask]
    gene_edc = (
        expr.groupby("GeneSymbol")["EDC"]
        .agg(lambda x: sorted(set(x)))
        .reset_index()
    )
    gene_edc["n_EDCs"] = gene_edc["EDC"].apply(len)
    gene_edc["EDCs"] = gene_edc["EDC"].apply(lambda x: ";".join(x))
    gene_edc = gene_edc.drop(columns=["EDC"]).sort_values(["n_EDCs", "GeneSymbol"], ascending=[False, True])

    rebuilt_core = gene_edc[gene_edc["n_EDCs"] >= MIN_EDC_PRIMARY].copy()
    rebuilt_set = set(rebuilt_core["GeneSymbol"].astype(str))
    if rebuilt_set != core:
        only_file = sorted(core - rebuilt_set)
        only_re = sorted(rebuilt_set - core)
        raise ValueError(
            f"Rebuilt >=3 expression set does not match locked TSV "
            f"(only_in_file={len(only_file)}, only_rebuilt={len(only_re)})"
        )

    strict_df = gene_edc[gene_edc["n_EDCs"] >= MIN_EDC_STRICT].copy()
    strict_path = OUT / "edc_core_genes_ge5_expression.tsv"
    strict_df[["GeneSymbol", "n_EDCs", "EDCs"]].to_csv(strict_path, sep="\t", index=False)

    info = {
        "n_core_ge3": int(len(core)),
        "n_strict_ge5": int(len(strict_df)),
        "core_source": str(RES_DISC / "edc_core_genes_ge3_expression.tsv"),
        "strict_source": "Rebuilt from edc_human_interactions.tsv; InteractionActions contains 'expression'; >=5 panel EDCs",
        "strict_path": str(strict_path),
        "rebuild_matches_locked_ge3": True,
        "n_ixn_rows": int(len(ixn)),
        "n_expression_ixn_rows": int(int(mask.sum())),
    }
    return core, set(strict_df["GeneSymbol"].astype(str)), core_df, strict_df, info


# ----- GPL annotation -----
def load_gpl(platform: str) -> pd.DataFrame:
    import gzip
    path = GPL_DIR / f"{platform}.annot.gz"
    rows = []
    annot_date = None
    annot_title = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        in_table = False
        header = None
        for line in f:
            if line.startswith("!Annotation_date"):
                annot_date = line.split("=", 1)[1].strip()
            elif line.startswith("!Annotation_platform_title"):
                annot_title = line.split("=", 1)[1].strip()
            elif line.startswith("!platform_table_begin"):
                in_table = True
                continue
            elif line.startswith("!platform_table_end"):
                break
            elif in_table:
                if header is None:
                    header = line.rstrip("\n").split("\t")
                    continue
                parts = line.rstrip("\n").split("\t")
                rec = {header[i]: parts[i] if i < len(parts) else "" for i in range(len(header))}
                rows.append(rec)
    df = pd.DataFrame(rows)
    df.attrs["annot_date"] = annot_date
    df.attrs["annot_title"] = annot_title
    df.attrs["path"] = str(path)
    df.attrs["md5"] = md5sum(path)
    return df


def probe_symbol_map(gpl: pd.DataFrame) -> pd.DataFrame:
    """Apply pre-specified probe filters and return probe-level map (pre-collapse)."""
    out = pd.DataFrame({
        "probe_id": gpl["ID"].astype(str),
        "gene_symbol_raw": gpl["Gene symbol"].astype(str).str.strip(),
        "gene_id": gpl["Gene ID"].astype(str).str.strip() if "Gene ID" in gpl.columns else "",
    })
    sym = out["gene_symbol_raw"]
    out["is_affx"] = out["probe_id"].str.upper().str.startswith("AFFX")
    out["is_blank"] = ~sym.notna() | sym.isin({"", "---", "nan", "NA", "null"})
    out["is_multigene"] = sym.str.contains("///", regex=False)
    out["keep"] = ~out["is_affx"] & ~out["is_blank"] & ~out["is_multigene"]
    out["gene_symbol"] = np.where(out["keep"], sym, pd.NA)
    return out


# ----- series matrix I/O -----
def parse_series_matrix(path: Path):
    import gzip

    sample_fields = {}
    char_rows = []
    processing = None
    platform = None
    series_title = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                expr = pd.read_csv(f, sep="\t", index_col=0)
                expr = expr.loc[~pd.Index(expr.index.astype(str)).str.startswith('!')]
                expr = expr.dropna(how='all')
                break
            if line.startswith("!Series_title"):
                series_title = line.rstrip("\n").split("\t", 1)[1].strip().strip('"')
            elif line.startswith("!Series_platform_id"):
                platform = line.rstrip("\n").split("\t", 1)[1].strip().strip('"')
            elif line.startswith("!Sample_data_processing") and processing is None:
                processing = line.rstrip("\n").split("\t", 1)[1].strip().strip('"')
            elif line.startswith("!Sample_"):
                key = line.split("\t", 1)[0][len("!Sample_"):]
                vals = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if key == "characteristics_ch1":
                    char_rows.append(vals)
                else:
                    sample_fields[key] = vals
    if expr.columns.dtype == object:
        expr.columns = [str(c).strip().strip('"') for c in expr.columns]
    expr.index = [str(i).strip().strip('"') for i in expr.index]
    expr = expr.apply(pd.to_numeric, errors="coerce")

    gsms = sample_fields.get("geo_accession", list(expr.columns))
    records = []
    for j, gsm in enumerate(gsms):
        rec = {"geo_accession": gsm}
        # Prefix !Sample_* fields so they cannot overwrite clinical
        # characteristics that reuse the same key (e.g. Sample_status vs
        # "status: alive/dead" in GSE50081 / GSE30219).
        for key, vals in sample_fields.items():
            if key == "geo_accession":
                continue
            if j < len(vals):
                rec[f"sample_{key}"] = vals[j]
        for row in char_rows:
            if j >= len(row):
                continue
            cell = row[j]
            if ":" not in cell:
                continue
            k, v = cell.split(":", 1)
            k, v = k.strip(), v.strip()
            if k in rec:
                nrep = 2
                while f"{k}#{nrep}" in rec:
                    nrep += 1
                rec[f"{k}#{nrep}"] = v
            else:
                rec[k] = v
        records.append(rec)
    pheno = pd.DataFrame(records).set_index("geo_accession")
    missing = [c for c in expr.columns if c not in pheno.index]
    extra = [i for i in pheno.index if i not in expr.columns]
    if missing or extra:
        warnings.warn(f"{path.name}: expr/pheno mismatch missing={len(missing)} extra={len(extra)}")
    common = [c for c in expr.columns if c in pheno.index]
    expr = expr[common]
    pheno = pheno.loc[common]
    meta = {
        "path": str(path),
        "md5": md5sum(path),
        "series_title": series_title,
        "platform": platform,
        "data_processing": processing,
        "n_probes": int(expr.shape[0]),
        "n_samples": int(expr.shape[1]),
        "intensity_min": float(np.nanmin(expr.to_numpy())),
        "intensity_max": float(np.nanmax(expr.to_numpy())),
        "n_nonfinite": int(np.size(expr.to_numpy()) - np.isfinite(expr.to_numpy()).sum()),
        "n_nonpositive": int(np.sum(np.isfinite(expr.to_numpy()) & (expr.to_numpy() <= 0))),
    }
    return pheno, expr, meta


def to_log2(expr: pd.DataFrame, already_log2: bool, label: str):
    arr = expr.to_numpy(dtype=float)
    info = {
        "accession": label,
        "already_log2_prespecified": already_log2,
        "raw_min": float(np.nanmin(arr)),
        "raw_max": float(np.nanmax(arr)),
        "n_nonpositive": int(np.sum(np.isfinite(arr) & (arr <= 0))),
        "transform": "none (already log2)" if already_log2 else "log2(intensity); no non-positive values expected",
    }
    if already_log2:
        return expr, info
    if info["n_nonpositive"] > 0:
        pos = arr[np.isfinite(arr) & (arr > 0)]
        floor = float(np.min(pos)) if pos.size else 1.0
        arr = np.where(np.isfinite(arr) & (arr <= 0), floor, arr)
        info["transform"] = f"log2 after flooring non-positive values at min positive ({floor})"
        info["floor_applied"] = floor
    else:
        info["floor_applied"] = None
    out = pd.DataFrame(np.log2(arr), index=expr.index, columns=expr.columns)
    info["log2_min"] = float(np.nanmin(out.to_numpy()))
    info["log2_max"] = float(np.nanmax(out.to_numpy()))
    return out, info


def collapse_to_genes(expr: pd.DataFrame, probe_map: pd.DataFrame, samples: list[str], series: str):
    """Keep, for each gene, the probe with highest mean expression in `samples`."""
    use = [s for s in samples if s in expr.columns]
    pm = probe_map.loc[probe_map["keep"]].copy()
    pm = pm[pm["probe_id"].isin(expr.index)]
    sub = expr.loc[pm["probe_id"], use]
    means = sub.mean(axis=1)
    pm = pm.set_index("probe_id")
    pm["mean_in_cohort"] = means
    pm = pm.sort_values(["gene_symbol", "mean_in_cohort"], ascending=[True, False])
    chosen = pm.groupby("gene_symbol", sort=False).head(1).reset_index()
    gene_expr = expr.loc[chosen["probe_id"], use].copy()
    gene_expr.index = chosen["gene_symbol"].tolist()
    if gene_expr.index.duplicated().any():
        gene_expr = gene_expr[~gene_expr.index.duplicated(keep="first")]
    chosen = chosen.rename(columns={"probe_id": "selected_probe", "gene_symbol": "GeneSymbol"})
    chosen["series"] = series
    return gene_expr, chosen, {
        "series": series,
        "n_analysis_samples_for_collapse": len(use),
        "n_probes_in_matrix": int(expr.shape[0]),
        "n_probes_kept_after_filter": int(len(pm)),
        "n_genes_after_collapse": int(gene_expr.shape[0]),
        "n_dropped_blank": int((probe_map["is_blank"] & ~probe_map["is_affx"]).sum()),
        "n_dropped_multigene": int(probe_map["is_multigene"].sum()),
        "n_dropped_affx": int(probe_map["is_affx"].sum()),
    }

# ----- statistics -----
def welch_deg(gene_expr: pd.DataFrame, tumor: list[str], normal: list[str]) -> pd.DataFrame:
    genes = gene_expr.index.tolist()
    Xt = gene_expr[tumor].to_numpy(dtype=float)
    Xn = gene_expr[normal].to_numpy(dtype=float)
    nt, nn = Xt.shape[1], Xn.shape[1]
    mt = Xt.mean(axis=1)
    mn = Xn.mean(axis=1)
    vt = Xt.var(axis=1, ddof=1)
    vn = Xn.var(axis=1, ddof=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        se = np.sqrt(vt / nt + vn / nn)
        tstat = (mt - mn) / se
        df = (vt / nt + vn / nn) ** 2 / ((vt / nt) ** 2 / (nt - 1) + (vn / nn) ** 2 / (nn - 1))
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
    _, fdr, _, _ = multipletests(res["pvalue"].values, method="fdr_bh")
    res["FDR"] = fdr
    res["significant"] = (res["FDR"] < FDR_CUTOFF) & (res["log2FC"].abs() >= ABS_LOG2FC)
    res["direction"] = np.where(res["log2FC"] > 0, "up", "down")
    res = res.sort_values(["significant", "FDR", "log2FC"], ascending=[False, True, False])
    return res


def enrichment(deg_df: pd.DataFrame, gene_set: set[str], set_name: str, cohort: str) -> dict:
    tested = set(deg_df["GeneSymbol"])
    deg = set(deg_df.loc[deg_df["significant"], "GeneSymbol"])
    gs_bg = gene_set & tested
    overlap = gs_bg & deg
    N = len(tested)
    K = len(gs_bg)
    n = len(deg)
    k = len(overlap)
    a = k
    b = K - k
    c = n - k
    d = N - K - n + k
    or_g, p_g = stats.fisher_exact([[a, c], [b, d]], alternative="greater")
    or_t, p_t = stats.fisher_exact([[a, c], [b, d]], alternative="two-sided")
    table_or = np.array([[a, b], [c, d]], dtype=float)
    if (table_or == 0).any():
        table_or = table_or + 0.5
        ci_note = "Haldane-Anscombe 0.5 correction for CI only"
    else:
        ci_note = None
    try:
        t2 = Table2x2(table_or)
        or_ci = t2.oddsratio_confint()
        or_ci_low, or_ci_high = float(or_ci[0]), float(or_ci[1])
    except Exception as e:
        or_ci_low, or_ci_high, ci_note = None, None, f"CI failed: {type(e).__name__}: {e}"
    if k == 0:
        p_hyper = 1.0
    else:
        p_hyper = float(stats.hypergeom.sf(k - 1, N, K, n))
    overlap_up = int(((deg_df["GeneSymbol"].isin(overlap)) & (deg_df["direction"] == "up")).sum())
    overlap_down = int(((deg_df["GeneSymbol"].isin(overlap)) & (deg_df["direction"] == "down")).sum())
    passed = bool(or_g > 1 and p_g < 0.05)
    return {
        "cohort": cohort,
        "gene_set": set_name,
        "N_background": N,
        "K_set_in_background": K,
        "n_DEG": n,
        "k_overlap": k,
        "n_overlap_up": overlap_up,
        "n_overlap_down": overlap_down,
        "n_set_not_on_array": int(len(gene_set - tested)),
        "contingency_a_set_and_DEG": int(a),
        "contingency_b_set_not_DEG": int(b),
        "contingency_c_DEG_not_set": int(c),
        "contingency_d_neither": int(d),
        "odds_ratio": float(or_g),
        "odds_ratio_ci95_low": or_ci_low,
        "odds_ratio_ci95_high": or_ci_high,
        "odds_ratio_ci_note": ci_note,
        "fisher_p_greater": float(p_g),
        "fisher_p_two_sided": float(p_t),
        "hypergeometric_p_upper": p_hyper,
        "success_criterion": "OR>1 and Fisher greater p<0.05",
        "passed_prespecified": passed,
        "n_DEG_up": int(((deg_df["significant"]) & (deg_df["direction"] == "up")).sum()),
        "n_DEG_down": int(((deg_df["significant"]) & (deg_df["direction"] == "down")).sum()),
    }


def six_gene_direction(deg_df: pd.DataFrame, cohort: str) -> pd.DataFrame:
    rows = []
    idx = deg_df.set_index("GeneSymbol")
    for g in OS_GENES:
        if g not in idx.index:
            rows.append({
                "cohort": cohort, "GeneSymbol": g, "present": False,
                "log2FC": np.nan, "pvalue": np.nan, "FDR": np.nan,
                "direction": "missing", "meets_DEG": False,
                "consistent_with_TCGA_up": False,
            })
            continue
        r = idx.loc[g]
        rows.append({
            "cohort": cohort, "GeneSymbol": g, "present": True,
            "mean_tumor": float(r["mean_tumor"]),
            "mean_normal": float(r["mean_normal"]),
            "log2FC": float(r["log2FC"]),
            "t": float(r["t"]),
            "pvalue": float(r["pvalue"]),
            "FDR": float(r["FDR"]),
            "direction": str(r["direction"]),
            "meets_DEG": bool(r["significant"]),
            "consistent_with_TCGA_up": bool(r["log2FC"] > 0),
        })
    return pd.DataFrame(rows)


def zscore_mean_signature(gene_expr: pd.DataFrame, samples: list[str], genes: list[str]):
    present = [g for g in genes if g in gene_expr.index]
    missing = [g for g in genes if g not in gene_expr.index]
    mat = gene_expr.loc[present, samples].to_numpy(dtype=float)
    mu = mat.mean(axis=1, keepdims=True)
    sd = mat.std(axis=1, ddof=0, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (mat - mu) / np.where(sd == 0, np.nan, sd)
        z = np.where(np.isfinite(z), z, 0.0)
    score = z.mean(axis=0)
    s = pd.Series(score, index=samples, name="signature_score")
    high = s >= s.median()
    info = {
        "genes_requested": genes,
        "genes_present": present,
        "genes_missing": missing,
        "complete_6gene": len(missing) == 0,
        "n_samples": len(samples),
        "n_high": int(high.sum()),
        "n_low": int((~high).sum()),
        "median_score": float(s.median()),
    }
    return s, high, info


def _cox_row(df: pd.DataFrame, duration_col: str, event_col: str, covariates: list[str], label: str) -> dict:
    use = df[covariates + [duration_col, event_col]].dropna().copy()
    X = use.copy()
    for c in list(covariates):
        if X[c].dtype == object or str(X[c].dtype) == "category":
            dummies = pd.get_dummies(X[c], prefix=c, drop_first=True)
            X = pd.concat([X.drop(columns=[c]), dummies], axis=1)
    covs_final = [c for c in X.columns if c not in {duration_col, event_col}]
    out = {
        "model": label,
        "n": int(len(X)),
        "n_events": int(X[event_col].sum()),
        "covariates": covs_final,
        "converged": False,
    }
    if X[event_col].sum() < 1 or len(X) < 10:
        out["error"] = "too few events or samples"
        return out
    cph = CoxPHFitter()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            cph.fit(X[[*covs_final, duration_col, event_col]], duration_col=duration_col, event_col=event_col)
        out["converged"] = True
        summ = cph.summary
        coefs = {}
        for name in summ.index:
            row = summ.loc[name]
            coefs[name] = {
                "HR": float(row["exp(coef)"]),
                "HR_ci95_low": float(row["exp(coef) lower 95%"]),
                "HR_ci95_high": float(row["exp(coef) upper 95%"]),
                "p": float(row["p"]),
                "coef": float(row["coef"]),
            }
        out["coefficients"] = coefs
        for key in ("high", "signature_score"):
            if key in coefs:
                out["focus"] = key
                out.update({
                    "HR": coefs[key]["HR"],
                    "HR_ci95_low": coefs[key]["HR_ci95_low"],
                    "HR_ci95_high": coefs[key]["HR_ci95_high"],
                    "p": coefs[key]["p"],
                })
                break
        out["concordance"] = float(cph.concordance_index_)
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
    return out


def survival_tests(score: pd.Series, high: pd.Series, time: pd.Series, event: pd.Series, label: str) -> tuple:
    df = pd.DataFrame({
        "signature_score": score,
        "high": high.astype(int),
        "time": pd.to_numeric(time, errors="coerce"),
        "event": pd.to_numeric(event, errors="coerce"),
    }).dropna()
    df = df[df["time"] > 0]
    res = {
        "label": label,
        "n": int(len(df)),
        "n_events": int(df["event"].sum()),
        "n_high": int(df["high"].sum()),
        "n_low": int((1 - df["high"]).sum()),
        "n_events_high": int(df.loc[df["high"] == 1, "event"].sum()),
        "n_events_low": int(df.loc[df["high"] == 0, "event"].sum()),
    }
    if df["high"].nunique() < 2 or df["event"].sum() < 1:
        res["error"] = "not enough groups or events"
        res["passed_prespecified"] = False
        return res, df
    lr = logrank_test(
        df.loc[df["high"] == 1, "time"], df.loc[df["high"] == 0, "time"],
        df.loc[df["high"] == 1, "event"], df.loc[df["high"] == 0, "event"],
    )
    res["logrank_p"] = float(lr.p_value)
    res["logrank_test_statistic"] = float(lr.test_statistic)
    uni_bin = _cox_row(df, "time", "event", ["high"], f"{label}: univariate Cox, median split")
    uni_cont = _cox_row(df, "time", "event", ["signature_score"], f"{label}: univariate Cox, continuous score")
    res["univariate_cox_binary"] = uni_bin
    res["univariate_cox_continuous"] = uni_cont
    hr = uni_bin.get("HR")
    p_cox = uni_bin.get("p")
    p_lr = res["logrank_p"]
    res["HR_binary"] = hr
    res["HR_binary_ci95_low"] = uni_bin.get("HR_ci95_low")
    res["HR_binary_ci95_high"] = uni_bin.get("HR_ci95_high")
    res["cox_binary_p"] = p_cox
    passed = bool(hr is not None and hr > 1 and ((p_lr is not None and p_lr < 0.05) or (p_cox is not None and p_cox < 0.05)))
    res["success_criterion"] = "high expression worse OS (HR>1) and (log-rank p<0.05 or univariate Cox p<0.05)"
    res["passed_prespecified"] = passed
    return res, df


def single_gene_survival(gene_expr: pd.DataFrame, samples: list[str], time: pd.Series, event: pd.Series, cohort: str) -> pd.DataFrame:
    rows = []
    for g in OS_GENES:
        rec = {"cohort": cohort, "GeneSymbol": g, "present": g in gene_expr.index}
        if g not in gene_expr.index:
            rows.append(rec)
            continue
        x = gene_expr.loc[g, samples]
        high = x >= x.median()
        df = pd.DataFrame({
            "expr": pd.to_numeric(x, errors="coerce"),
            "high": high.astype(int),
            "time": pd.to_numeric(time.loc[samples], errors="coerce"),
            "event": pd.to_numeric(event.loc[samples], errors="coerce"),
        }).dropna()
        df = df[df["time"] > 0]
        rec.update({
            "n": int(len(df)),
            "n_events": int(df["event"].sum()),
            "n_high": int(df["high"].sum()),
            "n_low": int((1 - df["high"]).sum()),
            "median_expr": float(x.median()),
        })
        if df["high"].nunique() < 2 or df["event"].sum() < 1:
            rec["error"] = "not enough groups or events"
            rows.append(rec)
            continue
        lr = logrank_test(
            df.loc[df["high"] == 1, "time"], df.loc[df["high"] == 0, "time"],
            df.loc[df["high"] == 1, "event"], df.loc[df["high"] == 0, "event"],
        )
        rec["logrank_p"] = float(lr.p_value)
        uni = _cox_row(df, "time", "event", ["high"], f"{cohort}:{g} median")
        rec["HR"] = uni.get("HR")
        rec["HR_ci95_low"] = uni.get("HR_ci95_low")
        rec["HR_ci95_high"] = uni.get("HR_ci95_high")
        rec["cox_p"] = uni.get("p")
        rec["direction_consistent_TCGA"] = bool(rec["HR"] is not None and rec["HR"] > 1)
        rows.append(rec)
    out = pd.DataFrame(rows)
    for pcol, fcol in (("logrank_p", "logrank_FDR"), ("cox_p", "cox_FDR")):
        mask = out[pcol].notna() if pcol in out.columns else pd.Series(False, index=out.index)
        fdr = np.full(len(out), np.nan)
        if mask.sum() > 0:
            _, adj, _, _ = multipletests(out.loc[mask, pcol].astype(float).values, method="fdr_bh")
            fdr[np.where(mask.values)[0]] = adj
        out[fcol] = fdr
    return out

# ----- cohort-specific phenotype -----
def parse_gse68465_stage(s: str):
    """AJCC 6th edition grouping for resected tumors (M0 assumed)."""
    if s is None or is_missing(s) or s == "pp":
        return pd.NA, pd.NA, pd.NA
    m = re.fullmatch(r"pN(X|\d)pT(\d)", str(s).strip())
    if not m:
        return pd.NA, pd.NA, pd.NA
    n_raw, t = m.group(1), int(m.group(2))
    if n_raw == "X":
        return t, pd.NA, pd.NA
    n = int(n_raw)
    if n == 0 and t in (1, 2):
        grp = "I"
    elif (n == 0 and t == 3) or (n == 1 and t in (1, 2)):
        grp = "II"
    elif n >= 2 or t >= 4 or (n == 1 and t >= 3):
        grp = "III"
    else:
        grp = pd.NA
    return t, n, grp


def map_smoking_68465(v):
    if v is None or is_missing(v) or str(v).strip() in {"--"}:
        return "Unknown"
    s = str(v).strip()
    if s == "Never smoked":
        return "Never"
    if s == "Smoked in the past":
        return "Former"
    if s == "Currently smoking":
        return "Current"
    return "Unknown"


# ----- plots -----
def _km_plot(df: pd.DataFrame, title: str, path: Path, time_label: str = "Time (months)", hr_text: str | None = None):
    fig, ax = plt.subplots(figsize=(6.2, 4.8))
    kmf = KaplanMeierFitter()
    colors = {0: "#2C7BB6", 1: "#D7191C"}
    labels = {0: "Low signature", 1: "High signature"}
    for g in (0, 1):
        sub = df[df["high"] == g]
        if sub.empty:
            continue
        kmf.fit(sub["time"], sub["event"], label=f"{labels[g]} (n={len(sub)}, events={int(sub['event'].sum())})")
        kmf.plot_survival_function(ax=ax, color=colors[g], ci_show=True, linewidth=2)
    ax.set_xlabel(time_label)
    ax.set_ylabel("Survival probability")
    ax.set_title(title)
    ax.set_ylim(0, 1.02)
    ax.grid(True, alpha=0.3)
    if hr_text:
        ax.text(0.98, 0.05, hr_text, transform=ax.transAxes, ha="right", va="bottom", fontsize=9,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.85, edgecolor="#cccccc"))
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)


def plot_six_km(gene_expr, samples, time, event, cohort, path, time_label="Time (months)", single_df=None):
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 7.2))
    kmf = KaplanMeierFitter()
    colors = {0: "#2C7BB6", 1: "#D7191C"}
    t = pd.to_numeric(time.loc[samples], errors="coerce")
    e = pd.to_numeric(event.loc[samples], errors="coerce")
    for ax, g in zip(axes.ravel(), OS_GENES):
        if g not in gene_expr.index:
            ax.set_title(f"{g} (not on array)")
            ax.axis("off")
            continue
        x = gene_expr.loc[g, samples]
        high = (x >= x.median()).astype(int)
        df = pd.DataFrame({"time": t, "event": e, "high": high}).dropna()
        df = df[df["time"] > 0]
        for gv in (0, 1):
            sub = df[df["high"] == gv]
            if sub.empty:
                continue
            lab = ("High" if gv else "Low") + f" n={len(sub)}"
            kmf.fit(pd.to_numeric(sub["time"], errors="coerce"),
                    pd.to_numeric(sub["event"], errors="coerce"), label=lab)
            kmf.plot_survival_function(ax=ax, color=colors[gv], ci_show=False, linewidth=1.8)
        txt = ""
        if single_df is not None and g in set(single_df["GeneSymbol"]):
            r = single_df.set_index("GeneSymbol").loc[g]
            hr = r.get("HR")
            p = r.get("logrank_p")
            fdr = r.get("logrank_FDR")
            if pd.notna(hr) and pd.notna(p):
                txt = f"HR={hr:.2f}\nlog-rank p={p:.3g}\nFDR={fdr:.3g}"
        ax.set_title(g)
        ax.set_ylim(0, 1.02)
        ax.grid(True, alpha=0.3)
        if txt:
            ax.text(0.98, 0.05, txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=8)
        ax.set_xlabel(time_label)
        ax.set_ylabel("OS")
    fig.suptitle(f"{cohort}: 6 pre-specified genes, median split", y=1.01, fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    fig.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def plot_forest(single_df: pd.DataFrame, title: str, path: Path):
    df = single_df.dropna(subset=["HR", "HR_ci95_low", "HR_ci95_high"]).copy()
    if df.empty:
        return
    df = df.set_index("GeneSymbol").loc[[g for g in OS_GENES if g in set(df["GeneSymbol"])]].reset_index()
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    y = np.arange(len(df))
    ax.axvline(1.0, color="#444444", lw=1, ls="--")
    ax.errorbar(df["HR"], y, xerr=[df["HR"] - df["HR_ci95_low"], df["HR_ci95_high"] - df["HR"]],
                fmt="o", color="#1B4F72", ecolor="#1B4F72", capsize=3, markersize=6)
    labels = []
    for _, r in df.iterrows():
        fdr = r.get("cox_FDR")
        p = r.get("cox_p")
        labels.append(f"{r['GeneSymbol']}  HR={r['HR']:.2f}  p={p:.3g}  FDR={fdr:.3g}")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Hazard ratio (high vs low, median split)")
    ax.set_title(title)
    ax.set_xlim(left=min(0.4, float(df["HR_ci95_low"].min()) * 0.85))
    ax.grid(True, axis="x", alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)


def plot_enrichment(rows: list[dict], path: Path):
    df = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    y = np.arange(len(df))
    ax.axvline(1.0, color="#444444", lw=1, ls="--")
    xerr_low = df["odds_ratio"] - df["odds_ratio_ci95_low"]
    xerr_high = df["odds_ratio_ci95_high"] - df["odds_ratio"]
    ax.errorbar(df["odds_ratio"], y, xerr=[xerr_low, xerr_high],
                fmt="o", color="#117A65", ecolor="#117A65", capsize=3, markersize=6)
    labels = []
    for _, r in df.iterrows():
        star = "PASS" if r["passed_prespecified"] else "FAIL"
        labels.append(f"{r['cohort']} {r['gene_set']}\nOR={r['odds_ratio']:.2f}  p={r['fisher_p_greater']:.3g}  {star}")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel("Odds ratio (EDC set enrichment among DEGs)")
    ax.set_title("Pre-specified enrichment tests")
    ax.grid(True, axis="x", alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)


def plot_direction_boxes(gene_expr: pd.DataFrame, tumor: list[str], normal: list[str], deg_df: pd.DataFrame, title: str, path: Path):
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 6.8))
    dmap = deg_df.set_index("GeneSymbol")
    for ax, g in zip(axes.ravel(), OS_GENES):
        if g not in gene_expr.index:
            ax.set_title(f"{g} (not on array)")
            ax.axis("off")
            continue
        t = gene_expr.loc[g, tumor].to_numpy(dtype=float)
        n = gene_expr.loc[g, normal].to_numpy(dtype=float)
        ax.boxplot([n, t], tick_labels=[f"Normal\nn={len(n)}", f"Tumor\nn={len(t)}"],
                   patch_artist=True,
                   boxprops=dict(facecolor="#D6EAF8"),
                   medianprops=dict(color="#1B4F72", linewidth=2))
        rng = np.random.default_rng(0)
        ax.scatter(1 + rng.uniform(-0.08, 0.08, size=len(n)), n, s=10, color="#2C7BB6", alpha=0.7, zorder=3)
        ax.scatter(2 + rng.uniform(-0.08, 0.08, size=len(t)), t, s=8, color="#D7191C", alpha=0.35, zorder=3)
        txt = ""
        if g in dmap.index:
            r = dmap.loc[g]
            txt = f"log2FC={r['log2FC']:.2f}\nFDR={r['FDR']:.3g}"
        ax.set_title(g)
        ax.set_ylabel("log2 expression")
        if txt:
            ax.text(0.98, 0.05, txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=8)
    fig.suptitle(title, y=1.01)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    fig.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def select_gse31210(pheno: pd.DataFrame):
    tissue = pheno.get("tissue", pd.Series(index=pheno.index, dtype=object)).astype(str).str.strip()
    tumor = pheno.index[tissue == "primary lung tumor"].tolist()
    normal = pheno.index[tissue == "normal lung"].tolist()
    out = pheno.copy()
    out["group"] = np.where(out.index.isin(tumor), "tumor",
                            np.where(out.index.isin(normal), "normal", "other"))
    age = pd.to_numeric(out.get("age (years)"), errors="coerce")
    if "age" in out.columns:
        age = age.fillna(pd.to_numeric(out["age"], errors="coerce"))
    out["age_years"] = age
    out["sex"] = out.get("gender")
    out["os_event"] = np.where(out.get("death") == "dead", 1, np.where(out.get("death") == "alive", 0, np.nan))
    out["os_days"] = pd.to_numeric(out.get("days before death/censor"), errors="coerce")
    out["os_months"] = out["os_days"] / (365.25 / 12)
    out["rfs_event"] = np.where(out.get("relapse") == "relapsed", 1,
                                np.where(out.get("relapse") == "not relapsed", 0, np.nan))
    out["rfs_days"] = pd.to_numeric(out.get("days before relapse/censor"), errors="coerce")
    out["rfs_months"] = out["rfs_days"] / (365.25 / 12)
    excl_col = "exclude for prognosis analysis due to incomplete resection or adjuvant therapy"
    out["geo_prognosis_exclude"] = out.get(excl_col)
    out["in_geo_prognosis_set"] = out["geo_prognosis_exclude"].eq("none")
    out["include_deg"] = out["group"].isin(["tumor", "normal"])
    notes = []
    if len(tumor) != 226 or len(normal) != 20:
        notes.append(f"Unexpected tissue counts: tumor={len(tumor)} normal={len(normal)} (expected 226 vs 20)")
    n_dead = int((out.loc[tumor, "os_event"] == 1).sum())
    n_relapse = int((out.loc[tumor, "rfs_event"] == 1).sum())
    n_prog = int(out.loc[tumor, "in_geo_prognosis_set"].sum())
    n_prog_dead = int(((out.loc[tumor, "in_geo_prognosis_set"]) & (out.loc[tumor, "os_event"] == 1)).sum())
    if n_dead != 35:
        notes.append(f"Deaths among 226 tumors={n_dead} (expected 35)")
    if n_relapse != 64:
        notes.append(f"Relapses among 226 tumors={n_relapse} (expected 64)")
    if n_prog != 204 or n_prog_dead != 30:
        notes.append(f"GEO prognosis set={n_prog} with {n_prog_dead} deaths (expected 204 / 30)")
    info = {
        "n_tumor": len(tumor),
        "n_normal": len(normal),
        "n_os_events_all226": n_dead,
        "n_os_alive_all226": int((out.loc[tumor, "os_event"] == 0).sum()),
        "n_rfs_events_all226": n_relapse,
        "n_geo_prognosis_set": n_prog,
        "n_os_events_prognosis204": n_prog_dead,
        "discrepancies_vs_plan": notes,
    }
    return tumor, normal, out, info


def select_gse68465(pheno: pd.DataFrame):
    state = pheno.get("disease_state", pd.Series(index=pheno.index, dtype=object)).astype(str)
    luad = pheno.index[state == "Lung Adenocarcinoma"].tolist()
    stratagene = pheno.index[state == "Normal"].tolist()
    out = pheno.copy()
    out["is_luad"] = out.index.isin(luad)
    out["is_stratagene_normal"] = out.index.isin(stratagene)
    out["source_center"] = out.get("sample_source_name_ch1", out.get("source_name_ch1", out.get("source", pd.Series(index=out.index, dtype=object))))
    out["sex"] = out.get("Sex")
    out["age_years"] = pd.to_numeric(out.get("age"), errors="coerce")
    out["os_event"] = np.where(out.get("vital_status") == "Dead", 1,
                               np.where(out.get("vital_status") == "Alive", 0, np.nan))
    out["os_months"] = pd.to_numeric(out.get("months_to_last_contact_or_death"), errors="coerce")
    tnm = out.get("disease_stage", pd.Series(index=out.index, dtype=object)).map(
        lambda s: parse_gse68465_stage(s) if pd.notna(s) else (pd.NA, pd.NA, pd.NA)
    )
    out["pT"] = [x[0] for x in tnm]
    out["pN"] = [x[1] for x in tnm]
    out["stage_group"] = [x[2] for x in tnm]
    out["smoking"] = out.get("smoking_history").map(map_smoking_68465) if "smoking_history" in out.columns else "Unknown"
    out["has_os_time"] = out["os_months"].notna() & (out["os_months"] > 0)
    os_samples = [s for s in luad if bool(out.loc[s, "has_os_time"]) and pd.notna(out.loc[s, "os_event"])]
    notes = []
    if len(luad) != 443:
        notes.append(f"LUAD n={len(luad)} (expected 443)")
    n_dead = int((out.loc[luad, "os_event"] == 1).sum())
    n_alive = int((out.loc[luad, "os_event"] == 0).sum())
    if n_dead != 236 or n_alive != 207:
        notes.append(f"vital_status Dead/Alive={n_dead}/{n_alive} (expected 236/207)")
    if len(stratagene) != 19:
        notes.append(f"Stratagene Normal n={len(stratagene)} (expected 19)")
    n_missing_time = len(luad) - len(os_samples)
    if n_missing_time:
        missing_ids = [s for s in luad if s not in os_samples]
        notes.append(
            f"Excluded {n_missing_time} LUAD sample(s) without usable OS time from survival analysis: {missing_ids}. "
            f"Survival n={len(os_samples)} (plan quoted 443 LUAD / 236 dead / 207 alive before applying the time filter)."
        )
    info = {
        "n_luad": len(luad),
        "n_stratagene_normal_excluded_from_all_analyses": len(stratagene),
        "n_os_analysis": len(os_samples),
        "n_dead_among_luad": n_dead,
        "n_alive_among_luad": n_alive,
        "n_dead_in_os_analysis": int((out.loc[os_samples, "os_event"] == 1).sum()),
        "n_alive_in_os_analysis": int((out.loc[os_samples, "os_event"] == 0).sum()),
        "n_missing_os_time": n_missing_time,
        "stage_group_counts": {str(k): int(v) for k, v in out.loc[os_samples, "stage_group"].value_counts(dropna=False).items()},
        "smoking_counts": {str(k): int(v) for k, v in out.loc[os_samples, "smoking"].value_counts(dropna=False).items()},
        "discrepancies_vs_plan": notes,
    }
    return luad, os_samples, out, info


def select_gse30219(pheno: pd.DataFrame):
    hist = pheno.get("histology", pd.Series(index=pheno.index, dtype=object)).astype(str).str.strip()
    source = pheno.get("sample_source_name_ch1", pheno.get("source_name_ch1", pd.Series(index=pheno.index, dtype=object))).astype(str)
    adc = pheno.index[hist == "ADC"].tolist()
    ntl = pheno.index[(hist == "NTL") | source.str.contains("Non Tumor", case=False, regex=False)].tolist()
    ntl = sorted(set(ntl))
    out = pheno.copy()
    out["group"] = np.where(out.index.isin(adc), "ADC",
                            np.where(out.index.isin(ntl), "NTL", "other"))
    notes = []
    if len(adc) != 85 or len(ntl) != 14:
        notes.append(f"ADC vs NTL = {len(adc)} vs {len(ntl)} (expected 85 vs 14)")
    dead = int((out.loc[adc, "status"].astype(str).str.upper() == "DEAD").sum()) if "status" in out.columns else None
    info = {
        "n_ADC": len(adc),
        "n_NTL": len(ntl),
        "n_other_excluded": int((out["group"] == "other").sum()),
        "histology_counts": hist.value_counts().to_dict(),
        "ADC_DEAD": dead,
        "discrepancies_vs_plan": notes,
    }
    return adc, ntl, out, info


def select_gse50081(pheno: pd.DataFrame):
    hist = pheno.get("histology", pd.Series(index=pheno.index, dtype=object)).astype(str)
    keep_hist = {"adenocarcinoma", "NSCLC-favor adenocarcinoma"}
    adeno = pheno.index[hist.isin(keep_hist)].tolist()
    out = pheno.copy()
    out["in_adeno_subgroup"] = out.index.isin(adeno)
    out["histology_raw"] = hist
    out["sex"] = out.get("Sex")
    out["age_years"] = pd.to_numeric(out.get("age"), errors="coerce")
    out["stage"] = out.get("Stage")
    out["os_years"] = pd.to_numeric(out.get("survival time"), errors="coerce")
    out["os_months"] = out["os_years"] * 12.0
    out["os_event"] = np.where(out.get("status").astype(str).str.lower() == "dead", 1,
                               np.where(out.get("status").astype(str).str.lower() == "alive", 0, np.nan))
    os_samples = [s for s in adeno if pd.notna(out.loc[s, "os_months"]) and out.loc[s, "os_months"] > 0 and pd.notna(out.loc[s, "os_event"])]
    notes = []
    n_ad = int((hist == "adenocarcinoma").sum())
    n_favor = int((hist == "NSCLC-favor adenocarcinoma").sum())
    n_dead = int((out.loc[adeno, "os_event"] == 1).sum())
    n_alive = int((out.loc[adeno, "os_event"] == 0).sum())
    if n_ad != 127 or n_favor != 1:
        notes.append(f"histology adenocarcinoma={n_ad}, favor={n_favor} (expected 127 + 1)")
    if n_dead != 52 or n_alive != 76:
        notes.append(f"adeno subgroup dead/alive={n_dead}/{n_alive} (expected 52/76)")
    info = {
        "n_adenocarcinoma": n_ad,
        "n_nsclc_favor_adenocarcinoma": n_favor,
        "n_adeno_subgroup": len(adeno),
        "n_os_analysis": len(os_samples),
        "n_dead": n_dead,
        "n_alive": n_alive,
        "n_dead_adenocarcinoma_only": int((out.loc[hist == "adenocarcinoma", "os_event"] == 1).sum()),
        "n_alive_adenocarcinoma_only": int((out.loc[hist == "adenocarcinoma", "os_event"] == 0).sum()),
        "time_unit": "GEO 'survival time' treated as years (series text refers to three-year OS); converted to months as years*12",
        "discrepancies_vs_plan": notes,
    }
    return adeno, os_samples, out, info


def tcga_direction_consistency(overlap_genes: list[str], ext_deg: pd.DataFrame) -> dict:
    """Descriptive comparison of log2FC sign vs TCGA discovery DEGs (not a success line)."""
    tcga = pd.read_csv(RES_DISC / "luad_deg_all.tsv", sep="\t", usecols=["GeneSymbol", "log2FC", "significant", "direction"])
    tcga = tcga.set_index("GeneSymbol")
    ext = ext_deg[ext_deg["GeneSymbol"].isin(overlap_genes) & ext_deg["significant"]].copy()
    n_same = n_opp = n_no_tcga = 0
    for _, r in ext.iterrows():
        g = r["GeneSymbol"]
        if g not in tcga.index:
            n_no_tcga += 1
            continue
        same = np.sign(r["log2FC"]) == np.sign(tcga.loc[g, "log2FC"])
        if same:
            n_same += 1
        else:
            n_opp += 1
    n = n_same + n_opp
    return {
        "n_external_overlap_DEG": int(len(ext)),
        "n_also_in_TCGA_matrix": n,
        "n_same_log2FC_sign": n_same,
        "n_opposite_log2FC_sign": n_opp,
        "n_not_in_TCGA_matrix": n_no_tcga,
        "fraction_same_sign": (n_same / n) if n else None,
    }

# ----- main -----
def main():
    t0 = datetime.now(TZ)
    ensure_dirs()
    print(f"[{now_iso()}] Starting pre-specified GEO validation", flush=True)

    pre_spec = {
        "timezone": "Asia/Shanghai",
        "started": t0.isoformat(timespec="seconds"),
        "os_genes": OS_GENES,
        "edc_thresholds": {"primary": MIN_EDC_PRIMARY, "strict_sensitivity": MIN_EDC_STRICT},
        "deg": {
            "test": "Welch two-sample t-test, two-sided",
            "abs_log2FC": ABS_LOG2FC,
            "fdr": "Benjamini-Hochberg",
            "fdr_cutoff": FDR_CUTOFF,
            "log2FC_definition": "mean(tumor)-mean(normal) on the log2 intensity scale",
        },
        "probe_collapse": "Among official GPL probes with a single Gene symbol (drop blank, '///' multi-gene, AFFX), keep the probe with the highest mean expression in that series' analysis samples.",
        "signature": "Per-gene z-score (population SD) within analysis samples, then mean; high = score >= median.",
        "enrichment_success": "Locked >=3-EDC set in GSE31210: OR>1 and Fisher greater p<0.05 (hypergeometric also reported).",
        "os_success": "GSE68465 6-gene signature, median split: HR>1 and (log-rank p<0.05 or univariate Cox p<0.05).",
        "already_log2": ALREADY_LOG2,
        "platforms": PLATFORM,
        "gpl_annot": "Official NCBI GEO GPL*.annot.gz, Annotation_date = Aug 09 2016",
        "excluded": [
            "Do not use KM-plotter",
            "Do not treat GSE68465 Stratagene Normal as biological normal",
            "Do not mix GTEx and TCGA",
            "Do not change genes, EDC thresholds, primary cohorts, or DEG cutoffs after seeing results",
        ],
    }
    write_json(PROV / "pre_specified_rules.json", pre_spec)

    checksum_lines = []
    for p in sorted(GEO.glob("GSE*_series_matrix.txt.gz")) + sorted(GPL_DIR.glob("GPL*.annot.gz")):
        checksum_lines.append(f"{md5sum(p)}  {p.name}")
    (PROV / "geo_checksums.md5").write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")

    core, strict, core_df, strict_df, gene_info = load_gene_sets()
    print(f"Gene sets: ge3={len(core)} ge5={len(strict)} (rebuild matches locked ge3)", flush=True)

    gpl_cache = {}
    pmap_cache = {}
    for plat in ("GPL570", "GPL96"):
        gpl_cache[plat] = load_gpl(plat)
        pmap_cache[plat] = probe_symbol_map(gpl_cache[plat])
        print(f"{plat} annot date={gpl_cache[plat].attrs.get('annot_date')} probes={len(gpl_cache[plat])}", flush=True)

    enrichment_rows = []
    direction_frames = []
    cohort_counts = {}
    scale_info = {}
    summary = {
        "started": t0.isoformat(timespec="seconds"),
        "timezone": "Asia/Shanghai",
        "gene_sets": gene_info,
        "os_genes": OS_GENES,
        "methods_locked": pre_spec,
        "data_checksums": checksum_lines,
    }

    # ========== GSE31210: primary DEG / enrichment ==========
    print("Parsing GSE31210...", flush=True)
    ph312, expr312_raw, meta312 = parse_series_matrix(GEO / "GSE31210_series_matrix.txt.gz")
    expr312, sc312 = to_log2(expr312_raw, ALREADY_LOG2["GSE31210"], "GSE31210")
    scale_info["GSE31210"] = {**meta312, **sc312}
    tumor312, normal312, ph312e, info312 = select_gse31210(ph312)
    analysis_samples_312 = tumor312 + normal312
    ge312, probe312, col312 = collapse_to_genes(expr312, pmap_cache["GPL570"], analysis_samples_312, "GSE31210")
    print(f"GSE31210 collapsed genes={col312['n_genes_after_collapse']} tumor={len(tumor312)} normal={len(normal312)}", flush=True)
    deg312 = welch_deg(ge312, tumor312, normal312)
    deg312.to_csv(DEGDIR / "GSE31210_deg_all.tsv", sep="\t", index=False)
    deg312[deg312["significant"]].to_csv(DEGDIR / "GSE31210_deg_sig.tsv", sep="\t", index=False)
    probe312.to_csv(DEGDIR / "GSE31210_selected_probes.tsv", sep="\t", index=False)
    ph312e.to_csv(SAMP / "GSE31210_samples.tsv", sep="\t")
    enr_ge3 = enrichment(deg312, core, "EDC_expression_ge3", "GSE31210")
    enr_ge5 = enrichment(deg312, strict, "EDC_expression_ge5", "GSE31210")
    overlap_ge3 = deg312.loc[deg312["significant"] & deg312["GeneSymbol"].isin(core), "GeneSymbol"].tolist()
    overlap_ge5 = deg312.loc[deg312["significant"] & deg312["GeneSymbol"].isin(strict), "GeneSymbol"].tolist()
    enr_ge3["tcga_direction_consistency"] = tcga_direction_consistency(overlap_ge3, deg312)
    enr_ge5["tcga_direction_consistency"] = tcga_direction_consistency(overlap_ge5, deg312)
    enrichment_rows.extend([enr_ge3, enr_ge5])
    dir312 = six_gene_direction(deg312, "GSE31210")
    direction_frames.append(dir312)
    plot_direction_boxes(ge312, tumor312, normal312, deg312,
                         "GSE31210: 6 OS genes, tumor vs normal (pre-specified, not a success line)",
                         FIG / "figV5_GSE31210_six_gene_direction.png")
    score312, high312, siginfo312 = zscore_mean_signature(ge312, tumor312, OS_GENES)
    ph312e.loc[tumor312, "signature_score"] = score312.loc[tumor312].values
    ph312e.loc[tumor312, "signature_high"] = high312.loc[tumor312].values
    surv312 = {}
    single312_all = {}
    for tag, samples, endpoint, evcol, tcol in [
        ("OS_all226", tumor312, "OS", "os_event", "os_months"),
        ("OS_geoPrognosis204", [s for s in tumor312 if bool(ph312e.loc[s, "in_geo_prognosis_set"])], "OS", "os_event", "os_months"),
        ("RFS_all226", tumor312, "RFS", "rfs_event", "rfs_months"),
        ("RFS_geoPrognosis204", [s for s in tumor312 if bool(ph312e.loc[s, "in_geo_prognosis_set"])], "RFS", "rfs_event", "rfs_months"),
    ]:
        sc, hi, _ = zscore_mean_signature(ge312, samples, OS_GENES)
        res, df = survival_tests(sc, hi, ph312e.loc[samples, tcol], ph312e.loc[samples, evcol], f"GSE31210 {tag}")
        surv312[tag] = res
        single312_all[tag] = single_gene_survival(ge312, samples, ph312e[tcol], ph312e[evcol], f"GSE31210_{tag}")
        if not df.empty:
            hr = res.get("HR_binary")
            p = res.get("logrank_p")
            txt = None
            if hr is not None and p is not None:
                txt = (f"HR={hr:.2f} (95% CI {res['HR_binary_ci95_low']:.2f}-{res['HR_binary_ci95_high']:.2f})\n"
                       f"log-rank p={p:.3g}\nCox p={res.get('cox_binary_p'):.3g}\nn={res['n']}, events={res['n_events']}")
            _km_plot(df, f"GSE31210 {tag}: 6-gene signature (secondary)", FIG / f"figV6_GSE31210_{tag}_signature_KM.png",
                     time_label="Time (months)", hr_text=txt)
    pd.concat(single312_all.values(), ignore_index=True).to_csv(SURVDIR / "GSE31210_single_gene_survival.tsv", sep="\t", index=False)
    write_json(SURVDIR / "GSE31210_signature_survival.json", surv312)
    ph312e.to_csv(SAMP / "GSE31210_samples.tsv", sep="\t")
    cohort_counts["GSE31210"] = {**info312, **col312, "signature": siginfo312,
                                 "n_genes_tested_DEG": int(len(deg312)),
                                 "n_DEG": int(deg312["significant"].sum())}

    # ========== GSE68465: primary OS ==========
    print("Parsing GSE68465...", flush=True)
    ph684, expr684_raw, meta684 = parse_series_matrix(GEO / "GSE68465_series_matrix.txt.gz")
    expr684, sc684 = to_log2(expr684_raw, ALREADY_LOG2["GSE68465"], "GSE68465")
    scale_info["GSE68465"] = {**meta684, **sc684}
    luad684, os684, ph684e, info684 = select_gse68465(ph684)
    ge684, probe684, col684 = collapse_to_genes(expr684, pmap_cache["GPL96"], luad684, "GSE68465")
    probe684.to_csv(SURVDIR / "GSE68465_selected_probes.tsv", sep="\t", index=False)
    print(f"GSE68465 genes={col684['n_genes_after_collapse']} LUAD={len(luad684)} OS n={len(os684)}", flush=True)
    score684, high684, siginfo684 = zscore_mean_signature(ge684, os684, OS_GENES)
    ph684e.loc[os684, "signature_score"] = score684.loc[os684].values
    ph684e.loc[os684, "signature_high"] = high684.loc[os684].astype(int).values
    ph684e.to_csv(SAMP / "GSE68465_samples.tsv", sep="\t")
    main_os, df684 = survival_tests(score684, high684, ph684e.loc[os684, "os_months"], ph684e.loc[os684, "os_event"],
                                    "GSE68465 OS, 6-gene signature (PRIMARY)")
    mv_df = df684.copy()
    mv_df["age_years"] = ph684e.loc[mv_df.index, "age_years"]
    mv_df["sex"] = ph684e.loc[mv_df.index, "sex"]
    mv_df["stage_group"] = ph684e.loc[mv_df.index, "stage_group"]
    mv_df["smoking"] = ph684e.loc[mv_df.index, "smoking"]
    mv_age_sex_stage = _cox_row(
        mv_df.dropna(subset=["age_years", "sex", "stage_group"]),
        "time", "event", ["high", "age_years", "sex", "stage_group"],
        "GSE68465 multivariable: signature (median) + age + sex + stage (AJCC6 I/II/III)",
    )
    mv_cont = _cox_row(
        mv_df.dropna(subset=["age_years", "sex", "stage_group"]),
        "time", "event", ["signature_score", "age_years", "sex", "stage_group"],
        "GSE68465 multivariable: signature (continuous) + age + sex + stage",
    )
    mv_smoke = _cox_row(
        mv_df.dropna(subset=["age_years", "sex", "stage_group", "smoking"]),
        "time", "event", ["high", "age_years", "sex", "stage_group", "smoking"],
        "GSE68465 multivariable additional: + smoking (Never/Former/Current/Unknown)",
    )
    main_os["multivariable_age_sex_stage_binary"] = mv_age_sex_stage
    main_os["multivariable_age_sex_stage_continuous"] = mv_cont
    main_os["multivariable_additional_smoking"] = mv_smoke
    single684 = single_gene_survival(ge684, os684, ph684e["os_months"], ph684e["os_event"], "GSE68465")
    single684.to_csv(SURVDIR / "GSE68465_single_gene_survival.tsv", sep="\t", index=False)
    write_json(SURVDIR / "GSE68465_signature_survival.json", main_os)
    sig_tbl = ph684e.loc[os684, ["vital_status", "os_event", "os_months", "sex", "age_years",
                                 "disease_stage", "stage_group", "smoking", "signature_score", "signature_high"]].copy()
    for g in OS_GENES:
        if g in ge684.index:
            sig_tbl[g] = ge684.loc[g, os684]
    sig_tbl.to_csv(SURVDIR / "GSE68465_signature_per_sample.tsv", sep="\t")
    hr_txt = None
    if main_os.get("HR_binary") is not None:
        hr_txt = (f"HR={main_os['HR_binary']:.2f} (95% CI {main_os['HR_binary_ci95_low']:.2f}-{main_os['HR_binary_ci95_high']:.2f})\n"
                  f"log-rank p={main_os['logrank_p']:.3g}\nCox p={main_os.get('cox_binary_p'):.3g}\n"
                  f"n={main_os['n']}, events={main_os['n_events']}")
    _km_plot(df684, "GSE68465: pre-specified 6-gene signature (primary OS test)",
             FIG / "figV2_GSE68465_signature_KM.png", hr_text=hr_txt)
    plot_six_km(ge684, os684, ph684e["os_months"], ph684e["os_event"], "GSE68465",
                FIG / "figV4_GSE68465_single_gene_KM.png", single_df=single684)
    plot_forest(single684, "GSE68465: single-gene Cox HR (median split; FDR across 6 tests)",
                FIG / "figV3_GSE68465_single_gene_forest.png")
    n_fdr_cons = int(((single684.get("direction_consistent_TCGA") == True) & (single684.get("logrank_FDR") < 0.05)).sum()) if "logrank_FDR" in single684.columns else 0
    cohort_counts["GSE68465"] = {**info684, **col684, "signature": siginfo684,
                                 "n_single_gene_FDR05_and_HR_gt1": n_fdr_cons}

    # ========== GSE30219: DEG sensitivity ==========
    print("Parsing GSE30219...", flush=True)
    ph302, expr302_raw, meta302 = parse_series_matrix(GEO / "GSE30219_series_matrix.txt.gz")
    expr302, sc302 = to_log2(expr302_raw, ALREADY_LOG2["GSE30219"], "GSE30219")
    scale_info["GSE30219"] = {**meta302, **sc302}
    adc302, ntl302, ph302e, info302 = select_gse30219(ph302)
    ge302, probe302, col302 = collapse_to_genes(expr302, pmap_cache["GPL570"], adc302 + ntl302, "GSE30219")
    deg302 = welch_deg(ge302, adc302, ntl302)
    deg302.to_csv(DEGDIR / "GSE30219_deg_all.tsv", sep="\t", index=False)
    deg302[deg302["significant"]].to_csv(DEGDIR / "GSE30219_deg_sig.tsv", sep="\t", index=False)
    probe302.to_csv(DEGDIR / "GSE30219_selected_probes.tsv", sep="\t", index=False)
    ph302e.to_csv(SAMP / "GSE30219_samples.tsv", sep="\t")
    enr302_ge3 = enrichment(deg302, core, "EDC_expression_ge3", "GSE30219")
    enr302_ge5 = enrichment(deg302, strict, "EDC_expression_ge5", "GSE30219")
    ov302 = deg302.loc[deg302["significant"] & deg302["GeneSymbol"].isin(core), "GeneSymbol"].tolist()
    enr302_ge3["tcga_direction_consistency"] = tcga_direction_consistency(ov302, deg302)
    enr302_ge5["tcga_direction_consistency"] = tcga_direction_consistency(
        deg302.loc[deg302["significant"] & deg302["GeneSymbol"].isin(strict), "GeneSymbol"].tolist(), deg302
    )
    enrichment_rows.extend([enr302_ge3, enr302_ge5])
    dir302 = six_gene_direction(deg302, "GSE30219")
    direction_frames.append(dir302)
    plot_direction_boxes(ge302, adc302, ntl302, deg302,
                         "GSE30219: 6 OS genes, ADC vs NTL (sensitivity)",
                         FIG / "figV5b_GSE30219_six_gene_direction.png")
    cohort_counts["GSE30219"] = {**info302, **col302,
                                 "n_genes_tested_DEG": int(len(deg302)),
                                 "n_DEG": int(deg302["significant"].sum())}

    # ========== GSE50081: secondary OS ==========
    print("Parsing GSE50081...", flush=True)
    ph500, expr500_raw, meta500 = parse_series_matrix(GEO / "GSE50081_series_matrix.txt.gz")
    expr500, sc500 = to_log2(expr500_raw, ALREADY_LOG2["GSE50081"], "GSE50081")
    scale_info["GSE50081"] = {**meta500, **sc500}
    adeno500, os500, ph500e, info500 = select_gse50081(ph500)
    ge500, probe500, col500 = collapse_to_genes(expr500, pmap_cache["GPL570"], adeno500, "GSE50081")
    probe500.to_csv(SURVDIR / "GSE50081_selected_probes.tsv", sep="\t", index=False)
    score500, high500, siginfo500 = zscore_mean_signature(ge500, os500, OS_GENES)
    ph500e.loc[os500, "signature_score"] = score500.loc[os500].values
    ph500e.loc[os500, "signature_high"] = high500.loc[os500].astype(int).values
    ph500e.to_csv(SAMP / "GSE50081_samples.tsv", sep="\t")
    sec_os, df500 = survival_tests(score500, high500, ph500e.loc[os500, "os_months"], ph500e.loc[os500, "os_event"],
                                   "GSE50081 adenocarcinoma subgroup OS, 6-gene signature (secondary)")
    single500 = single_gene_survival(ge500, os500, ph500e["os_months"], ph500e["os_event"], "GSE50081")
    single500.to_csv(SURVDIR / "GSE50081_single_gene_survival.tsv", sep="\t", index=False)
    write_json(SURVDIR / "GSE50081_signature_survival.json", sec_os)
    hr_txt = None
    if sec_os.get("HR_binary") is not None:
        hr_txt = (f"HR={sec_os['HR_binary']:.2f} (95% CI {sec_os['HR_binary_ci95_low']:.2f}-{sec_os['HR_binary_ci95_high']:.2f})\n"
                  f"log-rank p={sec_os['logrank_p']:.3g}\nCox p={sec_os.get('cox_binary_p'):.3g}\n"
                  f"n={sec_os['n']}, events={sec_os['n_events']}")
    _km_plot(df500, "GSE50081 adenocarcinoma subgroup: 6-gene signature (secondary OS)",
             FIG / "figV7_GSE50081_signature_KM.png", hr_text=hr_txt)
    plot_six_km(ge500, os500, ph500e["os_months"], ph500e["os_event"], "GSE50081 adeno",
                FIG / "figV7b_GSE50081_single_gene_KM.png", single_df=single500)
    cohort_counts["GSE50081"] = {**info500, **col500, "signature": siginfo500}

    enr_df = pd.DataFrame(enrichment_rows)
    enr_out = enr_df.copy()
    if "tcga_direction_consistency" in enr_out.columns:
        cons = pd.json_normalize(enr_out["tcga_direction_consistency"]).add_prefix("tcga_")
        enr_out = pd.concat([enr_out.drop(columns=["tcga_direction_consistency"]), cons], axis=1)
    enr_out.to_csv(DEGDIR / "enrichment_stats.tsv", sep="\t", index=False)
    plot_enrichment(enrichment_rows, FIG / "figV1_enrichment_OR.png")
    dir_all = pd.concat(direction_frames, ignore_index=True)
    dir_all.to_csv(DEGDIR / "six_gene_tumor_vs_normal.tsv", sep="\t", index=False)

    t1 = datetime.now(TZ)
    summary.update({
        "finished": t1.isoformat(timespec="seconds"),
        "runtime_seconds": (t1 - t0).total_seconds(),
        "intensity_scale": scale_info,
        "cohort_counts": cohort_counts,
        "primary_enrichment_GSE31210_ge3": enr_ge3,
        "sensitivity_enrichment_GSE31210_ge5": enr_ge5,
        "sensitivity_enrichment_GSE30219_ge3": enr302_ge3,
        "sensitivity_enrichment_GSE30219_ge5": enr302_ge5,
        "primary_OS_GSE68465_signature": main_os,
        "secondary_OS_GSE31210": surv312,
        "secondary_OS_GSE50081_signature": sec_os,
        "six_gene_direction": dir_all.to_dict(orient="records"),
        "single_gene_OS_GSE68465": single684.to_dict(orient="records"),
        "single_gene_OS_GSE50081": single500.to_dict(orient="records"),
        "primary_tests": {
            "enrichment_GSE31210_ge3_passed": enr_ge3["passed_prespecified"],
            "OS_GSE68465_signature_passed": main_os["passed_prespecified"],
            "both_primary_passed": bool(enr_ge3["passed_prespecified"] and main_os["passed_prespecified"]),
        },
        "descriptive_single_gene_GSE68465": {
            "n_present": int(single684["present"].sum()) if "present" in single684.columns else None,
            "n_HR_gt1_and_logrank_FDR_lt_0.05": n_fdr_cons,
            "note": "Descriptive only; not a success line.",
        },
    })
    write_json(OUT / "validation_summary.json", summary)
    write_json(SAMP / "cohort_counts.json", cohort_counts)
    print(json.dumps(to_py({
        "primary_enrichment_passed": enr_ge3["passed_prespecified"],
        "OR": enr_ge3["odds_ratio"],
        "p": enr_ge3["fisher_p_greater"],
        "k": enr_ge3["k_overlap"],
        "n_DEG": enr_ge3["n_DEG"],
        "N": enr_ge3["N_background"],
        "primary_OS_passed": main_os["passed_prespecified"],
        "HR": main_os.get("HR_binary"),
        "logrank_p": main_os.get("logrank_p"),
        "cox_p": main_os.get("cox_binary_p"),
        "n": main_os.get("n"),
        "events": main_os.get("n_events"),
        "finished": t1.isoformat(timespec="seconds"),
    }), indent=2))
    print(f"Wrote {OUT / 'validation_summary.json'}", flush=True)


if __name__ == "__main__":
    main()
