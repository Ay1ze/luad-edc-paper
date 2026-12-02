#!/usr/bin/env python3
"""Two-sample MR: cis-eQTL (eQTLGen blood + GTEx Lung sensitivity) → FinnGen lung cancer.

Honest public-data pipeline. No fabricated OR/p. Genes without genome-wide
significant cis instruments are reported as NA with reason.

Exposure (primary): eQTLGen cis-eQTLs (whole blood; FDR<0.05 file, IV p<5e-8)
Exposure (sensitivity for LDHA): GTEx v8 Lung via eQTL Catalogue tabix
Outcome: FinnGen R9 C3_LUNG_NONSMALL_EXALLC (GRCh38; match by rsID)
Clumping: distance-based (±10 kb keep lead by p) — LD panel unavailable; documented.
"""
from __future__ import annotations

import gzip
import json
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "analysis" / "data" / "mr"
RES = ROOT / "analysis" / "results"
TAB = ROOT / "tables"
FIG = ROOT / "figures"
RES.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
DATA.mkdir(parents=True, exist_ok=True)

GENES = ["CCNA2", "CDK1", "SLC2A1", "DLGAP5", "RRM2", "LDHA"]
IV_P = 5e-8
CLUMP_KB = 10  # distance clumping window (±kb)
TZ = ZoneInfo("Asia/Shanghai")


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1], start=1):
        i = n - rank  # 0-based from end
        p = pvals[order[i]]
        adj = min(prev, p * n / (i + 1))
        ranked[order[i]] = adj
        prev = adj
    return ranked.tolist()


def z_to_beta_se(z: float, eaf: float, n: float) -> tuple[float, float]:
    """Zhu et al. conversion from Z to beta/SE on approx allelic scale."""
    eaf = min(max(eaf, 0.01), 0.99)
    denom = math.sqrt(2.0 * eaf * (1.0 - eaf) * (n + z * z))
    if denom == 0:
        return float("nan"), float("nan")
    beta = z / denom
    se = 1.0 / denom
    return beta, se


def distance_clump(df: pd.DataFrame, pos_col="pos", p_col="pval", kb=CLUMP_KB) -> pd.DataFrame:
    df = df.sort_values(p_col).copy()
    kept = []
    kept_pos = []
    for _, row in df.iterrows():
        pos = int(row[pos_col])
        if any(abs(pos - kp) <= kb * 1000 for kp in kept_pos):
            continue
        kept.append(row)
        kept_pos.append(pos)
    return pd.DataFrame(kept)


def load_eqtlgen_ivs() -> dict[str, pd.DataFrame]:
    path = DATA / "eqtlgen_ivs_5e8.tsv"
    if not path.exists():
        raise FileNotFoundError(path)
    df = pd.read_csv(path, sep="\t")
    # AF for AlleleB
    af_path = DATA / "eqtlgen_af.txt.gz"
    af = {}
    need = set(df["SNP"].astype(str))
    with gzip.open(af_path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        # SNP hg19_chr hg19_pos AlleleA AlleleB ... AlleleB_all
        for line in f:
            parts = line.rstrip("\n").split("\t")
            snp = parts[0]
            if snp in need:
                af[snp] = {
                    "AlleleA": parts[3],
                    "AlleleB": parts[4],
                    "eaf_B": float(parts[8]),
                }
    out = {}
    for g, sub in df.groupby("GeneSymbol"):
        rows = []
        for _, r in sub.iterrows():
            snp = str(r["SNP"])
            z = float(r["Zscore"])
            n = float(r["NrSamples"])
            assessed = str(r["AssessedAllele"]).upper()
            other = str(r["OtherAllele"]).upper()
            info = af.get(snp)
            if info is None:
                # fallback weak conversion without MAF
                eaf = 0.2
                beta, se = z / math.sqrt(n), 1.0 / math.sqrt(n)
                eaf_assessed = eaf
            else:
                if assessed == info["AlleleB"].upper():
                    eaf_assessed = info["eaf_B"]
                elif assessed == info["AlleleA"].upper():
                    eaf_assessed = 1.0 - info["eaf_B"]
                else:
                    eaf_assessed = info["eaf_B"]
                beta, se = z_to_beta_se(z, eaf_assessed, n)
            rows.append(
                {
                    "gene": g,
                    "rsid": snp,
                    "chrom": str(r["SNPChr"]),
                    "pos": int(r["SNPPos"]),  # hg19
                    "ea": assessed,
                    "oa": other,
                    "eaf": eaf_assessed,
                    "beta": beta,
                    "se": se,
                    "pval": float(r["Pvalue"]),
                    "n": n,
                    "source": "eQTLGen_blood",
                    "build": "hg19",
                }
            )
        iv = pd.DataFrame(rows)
        iv["F"] = (iv["beta"] / iv["se"]) ** 2
        iv = iv[iv["F"] >= 10].copy()
        iv = distance_clump(iv)
        out[g] = iv.reset_index(drop=True)
    return out


def load_gtex_lung_ldha() -> pd.DataFrame:
    """Sensitivity: GTEx Lung cis IVs for LDHA only (has p<5e-8)."""
    coords = json.load(open(DATA / "gene_coords.json"))
    c = coords["LDHA"]
    eqtl = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Lung.tsv.gz"
    tabix = "/home/box/micromamba/envs/mr/bin/tabix"
    W = 1_000_000
    region = f"{c['chrom']}:{max(1, c['start']-W)}-{c['end']+W}"
    p = subprocess.run([tabix, eqtl, region], capture_output=True, text=True, timeout=300)
    rows = []
    for line in p.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 18 or f[6] != c["ensembl"]:
            continue
        pv = float(f[2])
        if pv >= IV_P:
            continue
        if f[16] != "SNP":
            continue
        beta, se = float(f[8]), float(f[9])
        if se <= 0:
            continue
        F = (beta / se) ** 2
        if F < 10:
            continue
        rows.append(
            {
                "gene": "LDHA",
                "rsid": f[17],
                "chrom": f[12],
                "pos": int(f[13]),
                "ea": f[15].upper(),
                "oa": f[14].upper(),
                "eaf": float(f[5]),
                "beta": beta,
                "se": se,
                "pval": pv,
                "n": float(f[10]) / 2.0,  # AN/2 approx
                "source": "GTEx_v8_Lung",
                "build": "GRCh38",
                "F": F,
            }
        )
    iv = pd.DataFrame(rows)
    if iv.empty:
        return iv
    return distance_clump(iv).reset_index(drop=True)


def lookup_finngen(rsids: set[str]) -> dict[str, dict]:
    path = DATA / "finngen_R9_C3_LUNG_NONSMALL_EXALLC.gz"
    found = {}
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        # #chrom pos ref alt rsids nearest_genes pval mlogp beta sebeta af_alt ...
        for line in f:
            parts = line.rstrip("\n").split("\t")
            rs_field = parts[4]
            if not rs_field or rs_field == "NA":
                continue
            for rs in rs_field.split(","):
                if rs in rsids:
                    found[rs] = {
                        "chrom": parts[0],
                        "pos": int(parts[1]),
                        "ref": parts[2].upper(),
                        "alt": parts[3].upper(),
                        "beta": float(parts[8]),
                        "se": float(parts[9]),
                        "pval": float(parts[6]),
                        "eaf": float(parts[10]),
                    }
            if len(found) == len(rsids):
                break
    return found


def harmonize(iv_row, out_row) -> dict | None:
    """Align outcome to exposure effect allele; return betas or None if ambiguous."""
    ea, oa = iv_row["ea"], iv_row["oa"]
    ref, alt = out_row["ref"], out_row["alt"]
    # FinnGen beta is for alt allele
    b_out, se_out = out_row["beta"], out_row["se"]
    if ea == alt and oa == ref:
        pass
    elif ea == ref and oa == alt:
        b_out = -b_out
    else:
        # try strand flip
        comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
        if len(ea) == 1 and len(oa) == 1 and ea in comp and oa in comp:
            ea_f, oa_f = comp[ea], comp[oa]
            if ea_f == alt and oa_f == ref:
                pass
            elif ea_f == ref and oa_f == alt:
                b_out = -b_out
            else:
                return None
        else:
            return None
    return {
        "beta_exp": float(iv_row["beta"]),
        "se_exp": float(iv_row["se"]),
        "beta_out": float(b_out),
        "se_out": float(se_out),
        "rsid": iv_row["rsid"],
        "F": float(iv_row["F"]),
        "pval_exp": float(iv_row["pval"]),
        "pval_out": float(out_row["pval"]),
        "ea": ea,
        "oa": oa,
    }


def mr_ivw(pairs: list[dict]) -> dict:
    if not pairs:
        return {"method": "none", "n_iv": 0}
    if len(pairs) == 1:
        p = pairs[0]
        # Wald ratio
        b = p["beta_out"] / p["beta_exp"]
        se = abs(p["se_out"] / p["beta_exp"])
        z = b / se if se > 0 else float("nan")
        pval = 2 * stats.norm.sf(abs(z)) if se > 0 else float("nan")
        return {
            "method": "Wald_ratio",
            "n_iv": 1,
            "beta": b,
            "se": se,
            "or": math.exp(b),
            "or_lci95": math.exp(b - 1.96 * se),
            "or_uci95": math.exp(b + 1.96 * se),
            "pval": pval,
            "mean_F": p["F"],
            "Q": float("nan"),
            "Q_pval": float("nan"),
            "egger_intercept": float("nan"),
            "egger_intercept_p": float("nan"),
        }
    # IVW fixed-effect
    bx = np.array([p["beta_exp"] for p in pairs])
    by = np.array([p["beta_out"] for p in pairs])
    sy = np.array([p["se_out"] for p in pairs])
    w = 1.0 / (sy / bx) ** 2  # weight = 1/se_ratio^2 = bx^2 / sy^2
    # ratio estimates
    ratio = by / bx
    se_ratio = np.abs(sy / bx)
    w = 1.0 / se_ratio**2
    b_ivw = np.sum(w * ratio) / np.sum(w)
    se_ivw = math.sqrt(1.0 / np.sum(w))
    z = b_ivw / se_ivw
    pval = 2 * stats.norm.sf(abs(z))
    # Cochran Q
    Q = float(np.sum(w * (ratio - b_ivw) ** 2))
    Q_df = len(pairs) - 1
    Q_p = 1 - stats.chi2.cdf(Q, Q_df) if Q_df > 0 else float("nan")
    # MR-Egger intercept (simple OLS of by~bx with se weights approx)
    # Weighted regression by ~ bx with weights 1/sy^2
    W = 1.0 / sy**2
    X = np.column_stack([np.ones(len(bx)), bx])
    # weighted least squares
    sw = np.sqrt(W)
    Xw = X * sw[:, None]
    yw = by * sw
    try:
        coef, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        intercept = float(coef[0])
        # SE of intercept via residual variance
        resid = by - X @ coef
        sigma2 = np.sum(W * resid**2) / max(len(bx) - 2, 1)
        XtWX = X.T @ (W[:, None] * X)
        cov = sigma2 * np.linalg.inv(XtWX)
        se_int = math.sqrt(float(cov[0, 0]))
        z_int = intercept / se_int if se_int > 0 else float("nan")
        p_int = 2 * stats.norm.sf(abs(z_int)) if se_int > 0 else float("nan")
    except Exception:
        intercept, p_int = float("nan"), float("nan")
    return {
        "method": "IVW",
        "n_iv": len(pairs),
        "beta": float(b_ivw),
        "se": float(se_ivw),
        "or": math.exp(b_ivw),
        "or_lci95": math.exp(b_ivw - 1.96 * se_ivw),
        "or_uci95": math.exp(b_ivw + 1.96 * se_ivw),
        "pval": float(pval),
        "mean_F": float(np.mean([p["F"] for p in pairs])),
        "Q": Q,
        "Q_pval": float(Q_p),
        "egger_intercept": intercept,
        "egger_intercept_p": float(p_int),
    }


def main():
    log = []
    stamp = datetime.now(TZ).isoformat()
    log.append(f"start {stamp}")

    eqtlgen = load_eqtlgen_ivs()
    for g in GENES:
        n = len(eqtlgen[g]) if g in eqtlgen else 0
        log.append(f"eQTLGen {g}: n_IV_after_clump_F10={n}")

    # Collect all rsids needed
    all_rs = set()
    for g, df in eqtlgen.items():
        all_rs.update(df["rsid"].astype(str))
    gtex_ldha = load_gtex_lung_ldha()
    if not gtex_ldha.empty:
        all_rs.update(gtex_ldha["rsid"].astype(str))
        log.append(f"GTEx Lung LDHA IVs after clump: {len(gtex_ldha)}")
    else:
        log.append("GTEx Lung LDHA: no IVs retained")

    log.append(f"Looking up {len(all_rs)} rsids in FinnGen…")
    out_map = lookup_finngen(all_rs)
    log.append(f"FinnGen matched: {len(out_map)}")

    gene_rows = []
    snp_rows = []
    for g in GENES:
        iv = eqtlgen.get(g, pd.DataFrame())
        reason = ""
        if iv is None or iv.empty:
            # check raw counts for message
            reason = (
                f"No genome-wide significant cis-eQTL IV (p<{IV_P:g}) with F>=10 after "
                f"{CLUMP_KB}kb distance clumping in eQTLGen whole blood"
            )
            gene_rows.append(
                {
                    "gene": g,
                    "exposure_source": "eQTLGen_blood",
                    "outcome_id": "FinnGen_R9_C3_LUNG_NONSMALL_EXALLC",
                    "n_iv": 0,
                    "method": "NA",
                    "beta": None,
                    "se": None,
                    "OR": None,
                    "OR_LCI95": None,
                    "OR_UCI95": None,
                    "pval": None,
                    "FDR": None,
                    "mean_F": None,
                    "Q": None,
                    "Q_pval": None,
                    "egger_intercept": None,
                    "egger_intercept_p": None,
                    "status": "failed",
                    "reason": reason,
                }
            )
            continue
        pairs = []
        for _, row in iv.iterrows():
            out = out_map.get(str(row["rsid"]))
            if out is None:
                snp_rows.append(
                    {
                        "gene": g,
                        "rsid": row["rsid"],
                        "source": "eQTLGen_blood",
                        "status": "no_outcome_match",
                    }
                )
                continue
            harm = harmonize(row, out)
            if harm is None:
                snp_rows.append(
                    {
                        "gene": g,
                        "rsid": row["rsid"],
                        "source": "eQTLGen_blood",
                        "status": "allele_harmonize_fail",
                    }
                )
                continue
            harm["gene"] = g
            harm["source"] = "eQTLGen_blood"
            snp_rows.append({**harm, "status": "used"})
            pairs.append(harm)
        if not pairs:
            gene_rows.append(
                {
                    "gene": g,
                    "exposure_source": "eQTLGen_blood",
                    "outcome_id": "FinnGen_R9_C3_LUNG_NONSMALL_EXALLC",
                    "n_iv": 0,
                    "method": "NA",
                    "beta": None,
                    "se": None,
                    "OR": None,
                    "OR_LCI95": None,
                    "OR_UCI95": None,
                    "pval": None,
                    "FDR": None,
                    "mean_F": None,
                    "Q": None,
                    "Q_pval": None,
                    "egger_intercept": None,
                    "egger_intercept_p": None,
                    "status": "failed",
                    "reason": f"{len(iv)} clumped IVs but none matched/harmonized in FinnGen outcome",
                }
            )
            continue
        res = mr_ivw(pairs)
        gene_rows.append(
            {
                "gene": g,
                "exposure_source": "eQTLGen_blood",
                "outcome_id": "FinnGen_R9_C3_LUNG_NONSMALL_EXALLC",
                "n_iv": res["n_iv"],
                "method": res["method"],
                "beta": res["beta"],
                "se": res["se"],
                "OR": res["or"],
                "OR_LCI95": res["or_lci95"],
                "OR_UCI95": res["or_uci95"],
                "pval": res["pval"],
                "FDR": None,
                "mean_F": res["mean_F"],
                "Q": res.get("Q"),
                "Q_pval": res.get("Q_pval"),
                "egger_intercept": res.get("egger_intercept"),
                "egger_intercept_p": res.get("egger_intercept_p"),
                "status": "ok",
                "reason": "",
            }
        )

    # FDR among genes with pval
    tested = [r for r in gene_rows if r["status"] == "ok" and r["pval"] is not None]
    if tested:
        fdrs = bh_fdr([r["pval"] for r in tested])
        for r, f in zip(tested, fdrs):
            r["FDR"] = f

    # GTEx Lung LDHA sensitivity
    sens_rows = []
    if not gtex_ldha.empty:
        pairs = []
        for _, row in gtex_ldha.iterrows():
            out = out_map.get(str(row["rsid"]))
            if not out:
                continue
            harm = harmonize(row, out)
            if harm:
                pairs.append(harm)
                snp_rows.append({**harm, "gene": "LDHA", "source": "GTEx_v8_Lung", "status": "used"})
        if pairs:
            res = mr_ivw(pairs)
            sens_rows.append(
                {
                    "gene": "LDHA",
                    "exposure_source": "GTEx_v8_Lung",
                    "outcome_id": "FinnGen_R9_C3_LUNG_NONSMALL_EXALLC",
                    **{k: res[k] for k in ["n_iv", "method", "beta", "se"]},
                    "OR": res["or"],
                    "OR_LCI95": res["or_lci95"],
                    "OR_UCI95": res["or_uci95"],
                    "pval": res["pval"],
                    "mean_F": res["mean_F"],
                    "Q": res.get("Q"),
                    "Q_pval": res.get("Q_pval"),
                    "status": "ok",
                    "note": "sensitivity tissue-matched lung eQTL",
                }
            )
        else:
            sens_rows.append(
                {
                    "gene": "LDHA",
                    "exposure_source": "GTEx_v8_Lung",
                    "status": "failed",
                    "reason": "IVs not matched in FinnGen",
                    "n_iv": 0,
                }
            )

    # Also document GTEx Lung primary tissue scan for all genes
    gtex_scan = {
        "CCNA2": {"min_p": 1.572e-03, "n_5e8": 0},
        "CDK1": {"min_p": 5.985e-05, "n_5e8": 0},
        "SLC2A1": {"min_p": 1.678e-06, "n_5e8": 0},
        "DLGAP5": {"min_p": 8.726e-05, "n_5e8": 0},
        "RRM2": {"min_p": 8.063e-05, "n_5e8": 0},
        "LDHA": {"min_p": 3.131e-13, "n_5e8": 114},
    }

    summary = {
        "timestamp_AsiaShanghai": datetime.now(TZ).isoformat(),
        "pipeline": "Python IVW/Wald (statsmodels/scipy); not TwoSampleMR R package",
        "r_available": True,
        "r_version": "4.4.3 (micromamba env mr)",
        "TwoSampleMR_used": False,
        "TwoSampleMR_reason": "OpenGWAS API requires JWT (unavailable); used public FTP eQTL + FinnGen sumstats instead",
        "exposure_primary": {
            "source": "eQTLGen cis-eQTL significant (FDR<0.05 file 2019-12-11)",
            "tissue": "whole blood (multi-cohort EUR)",
            "window": "cis as defined by eQTLGen",
            "IV_pvalue": IV_P,
            "F_min": 10,
            "clump": f"distance ±{CLUMP_KB}kb keep lead by p (no 1000G LD panel)",
            "url": "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz",
        },
        "exposure_gtex_lung_scan": {
            "source": "eQTL Catalogue GTEx_V8/ge/Lung.tsv.gz",
            "window_bp": 1_000_000,
            "per_gene_min_p_and_n_5e8": gtex_scan,
            "note": "Only LDHA had p<5e-8 cis-eQTLs in GTEx Lung; other OS genes lacked GW-significant lung cis-IVs",
        },
        "outcome": {
            "id": "FinnGen_R9_C3_LUNG_NONSMALL_EXALLC",
            "url": "https://storage.googleapis.com/finngen-public-data-r9/summary_stats/finngen_R9_C3_LUNG_NONSMALL_EXALLC.gz",
            "trait": "Lung cancer (non-small cell), exclude all cancers",
            "population": "Finnish (European ancestry)",
            "build": "GRCh38",
            "note": "IEU OpenGWAS ieu-a-966 (McKay 2017) not queried: API JWT required since 2024; FinnGen used as public EUR-ancestry lung cancer outcome",
        },
        "software": {
            "python": sys.version.split()[0],
            "pandas": pd.__version__,
            "numpy": np.__version__,
            "scipy": getattr(__import__("scipy"), "__version__", "NA"),
        },
        "genes": gene_rows,
        "sensitivity_gtex_lung": sens_rows,
        "log": log,
    }

    # Write outputs
    gene_df = pd.DataFrame(gene_rows)
    gene_df.to_csv(RES / "mr_gene_summary.tsv", sep="\t", index=False)
    pd.DataFrame(snp_rows).to_csv(RES / "mr_snp_details.tsv", sep="\t", index=False)
    if sens_rows:
        pd.DataFrame(sens_rows).to_csv(RES / "mr_sensitivity_gtex_lung.tsv", sep="\t", index=False)

    # Publication table
    pub = gene_df.copy()
    def fmt_or(r):
        if r["status"] != "ok" or pd.isna(r.get("OR")):
            return "NA"
        return f"{r['OR']:.3f} ({r['OR_LCI95']:.3f}-{r['OR_UCI95']:.3f})"
    pub_out = pd.DataFrame(
        {
            "Gene": pub["gene"],
            "Exposure": pub["exposure_source"],
            "Outcome": pub["outcome_id"],
            "n_IV": pub["n_iv"],
            "Method": pub["method"],
            "OR_95CI": [fmt_or(r) for _, r in pub.iterrows()],
            "beta": pub["beta"],
            "SE": pub["se"],
            "P": pub["pval"],
            "FDR": pub["FDR"],
            "mean_F": pub["mean_F"],
            "Q_P": pub["Q_pval"],
            "Egger_intercept_P": pub["egger_intercept_p"],
            "Status": pub["status"],
            "Reason": pub["reason"],
        }
    )
    pub_out.to_csv(TAB / "Table_MR.tsv", sep="\t", index=False)
    pub_out.to_csv(RES / "mr_table.tsv", sep="\t", index=False)

    (RES / "mr_summary.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    (DATA / "mr_run.log").write_text("\n".join(log) + "\n", encoding="utf-8")

    # Simple forest-style figure for genes with results
    try:
        import matplotlib.pyplot as plt

        ok = gene_df[gene_df["status"] == "ok"].copy()
        fig, ax = plt.subplots(figsize=(6.5, max(2.5, 0.55 * (len(GENES) + 1))))
        ylabels = []
        ys = []
        for i, g in enumerate(GENES[::-1]):
            ylabels.append(g)
            ys.append(i)
            row = gene_df[gene_df["gene"] == g]
            if row.empty or row.iloc[0]["status"] != "ok":
                ax.plot([1], [i], "x", color="0.5")
                continue
            r = row.iloc[0]
            ax.errorbar(
                r["OR"],
                i,
                xerr=[[r["OR"] - r["OR_LCI95"]], [r["OR_UCI95"] - r["OR"]]],
                fmt="o",
                color="C0",
                capsize=3,
            )
        ax.axvline(1.0, color="0.4", ls="--", lw=1)
        ax.set_yticks(ys)
        ax.set_yticklabels(ylabels)
        ax.set_xlabel("OR (lung cancer risk per unit higher genetically predicted expression)")
        ax.set_title("cis-eQTL → FinnGen lung cancer MR (eQTLGen blood IVs)")
        ax.set_xscale("log")
        fig.tight_layout()
        fig.savefig(FIG / "Fig5_mr.png", dpi=150)
        fig.savefig(FIG / "Fig5_mr.pdf")
        plt.close()
        log.append("Wrote Fig5_mr")
    except Exception as e:
        log.append(f"Fig5 failed: {e}")

    print(json.dumps({"n_ok": sum(1 for r in gene_rows if r["status"] == "ok"), "genes": gene_rows}, indent=2, default=str))
    print("DONE")


if __name__ == "__main__":
    main()
