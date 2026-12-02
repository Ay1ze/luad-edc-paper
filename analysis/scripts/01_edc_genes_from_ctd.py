#!/usr/bin/env python3
"""Extract curated human chem-gene interactions for selected EDCs from CTD bulk download.
Provenance: CTD_chem_gene_ixns.tsv.gz, report created Thu Oct 29 2026 (file header).
URL: https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz
"""
from __future__ import annotations
import gzip
from pathlib import Path
from collections import defaultdict
import json
import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data"
OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(parents=True, exist_ok=True)

# Preferred CTD ChemicalIDs (MeSH accession without MESH: prefix as stored in ixns file)
EDCS = {
    "BPA": {"ChemicalID": "C006780", "ChemicalName": "bisphenol A", "CAS": "80-05-7"},
    "BPS": {"ChemicalID": "C543008", "ChemicalName": "bisphenol S", "CAS": ""},
    "BPF": {"ChemicalID": "C000611646", "ChemicalName": "bisphenol F", "CAS": ""},
    "DEHP": {"ChemicalID": "D004051", "ChemicalName": "Diethylhexyl Phthalate", "CAS": "117-81-7"},
    "DBP": {"ChemicalID": "D003993", "ChemicalName": "Dibutyl Phthalate", "CAS": "84-74-2"},
    "DINP": {"ChemicalID": "C012125", "ChemicalName": "diisononyl phthalate", "CAS": "28553-12-0"},
    "PCB-153": {"ChemicalID": "C014024", "ChemicalName": "2,4,5,2',4',5'-hexachlorobiphenyl", "CAS": "35065-27-1"},
    "TCDD": {"ChemicalID": "D013749", "ChemicalName": "Tetrachlorodibenzodioxin", "CAS": "1746-01-6"},
    "DDT": {"ChemicalID": "D003634", "ChemicalName": "DDT", "CAS": "50-29-3"},
    "DDE": {"ChemicalID": "D003633", "ChemicalName": "Dichlorodiphenyl Dichloroethylene", "CAS": "72-55-9"},
    "chlorpyrifos": {"ChemicalID": "D004390", "ChemicalName": "Chlorpyrifos", "CAS": "2921-88-2"},
    "BDE-47": {"ChemicalID": "C511295", "ChemicalName": "2,2',4,4'-tetrabromodiphenyl ether", "CAS": ""},
    "PFOS": {"ChemicalID": "C076994", "ChemicalName": "perfluorooctane sulfonic acid", "CAS": "1763-23-1"},
}
ID2ABBR = {v["ChemicalID"]: k for k, v in EDCS.items()}

ixn_path = DATA / "CTD_chem_gene_ixns.tsv.gz"
rows = []
n_lines = 0
with gzip.open(ixn_path, "rt", encoding="utf-8", errors="replace") as f:
    for line in f:
        if line.startswith("#"):
            continue
        n_lines += 1
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 11:
            continue
        chem_id = parts[1]
        if chem_id not in ID2ABBR:
            continue
        if parts[7] != "9606":  # Homo sapiens only
            continue
        rows.append({
            "EDC": ID2ABBR[chem_id],
            "ChemicalName": parts[0],
            "ChemicalID": chem_id,
            "CasRN": parts[2],
            "GeneSymbol": parts[3],
            "GeneID": parts[4],
            "GeneForms": parts[5],
            "Organism": parts[6],
            "OrganismID": parts[7],
            "Interaction": parts[8],
            "InteractionActions": parts[9],
            "PubMedIDs": parts[10],
        })

df = pd.DataFrame(rows)
df.to_csv(OUT / "edc_human_interactions.tsv", sep="\t", index=False)

# Gene-level summary: unique genes per EDC and across EDCs
gene_edc = df.groupby("GeneSymbol")["EDC"].agg(lambda x: sorted(set(x))).reset_index()
gene_edc["n_EDCs"] = gene_edc["EDC"].apply(len)
gene_edc["EDCs"] = gene_edc["EDC"].apply(lambda x: ";".join(x))
gene_edc = gene_edc.drop(columns=["EDC"]).sort_values(["n_EDCs", "GeneSymbol"], ascending=[False, True])
gene_edc.to_csv(OUT / "edc_gene_universe.tsv", sep="\t", index=False)

per_edc = df.groupby("EDC")["GeneSymbol"].nunique().reindex(EDCS.keys())
summary = {
    "source_file": str(ixn_path.name),
    "source_url": "https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz",
    "ctd_report_created": "Thu Oct 29 12:43:06 EDT 2026",
    "organism_filter": "Homo sapiens (OrganismID=9606)",
    "n_ixn_rows_scanned_noncomment": n_lines,
    "n_human_ixns_selected_EDCs": int(len(df)),
    "n_unique_genes": int(df["GeneSymbol"].nunique()),
    "genes_per_EDC": {k: int(v) for k, v in per_edc.items()},
    "chemical_map": EDCS,
}
with open(OUT / "edc_extraction_summary.json", "w") as f:
    json.dump(summary, f, indent=2)

print(json.dumps(summary, indent=2))
print("Top multi-EDC genes:")
print(gene_edc.head(20).to_string(index=False))
