#!/usr/bin/env python3
"""Module B/E (programme level) -- relative turnover of lineage programmes
across potency states, using broad GO programmes for gene coverage.

Reads results/turnover_rates.csv.gz (from 02_turnover.py). For each state,
k_rel = k_gene - median(k over all fitted genes) removes the global
library-normalisation factor of the actinomycin-D experiment. A programme's
turnover is the expression-weighted mean k_rel; the "resetting advantage" of a
lineage is k_rel in its mismatched states minus k_rel in its matched state.

Outputs
-------
results/turnover_go_programmes.tsv
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L

STATES = ["hPSC", "mesoderm", "endoderm", "ectoderm"]
MATCHED = {"Endoderm": "endoderm", "Mesoderm": "mesoderm",
           "Ectoderm": "ectoderm", "Trophectoderm": None, "Pluripotency": "hPSC"}
GO_TERMS = {
    "Endoderm": "Endoderm Development (GO:0007492)",
    "Mesoderm": "Mesoderm Development (GO:0007498)",
    "Ectoderm": "Ectoderm Development (GO:0007398)",
    "Trophectoderm": "Placenta Development (GO:0001890)",
}


def main():
    rates = pd.read_csv(os.path.join(L.RESULTS, "turnover_rates.csv.gz"))
    go = L.load_gmt(os.path.join(L.CACHE, "genesets", "go_bp_2023.gmt"))
    with open(os.path.join(L.CONFIGS, "programmes.json")) as f:
        hand = json.load(f)["human"]
    progs = {"Pluripotency": hand["Pluripotency"]}
    for name, term in GO_TERMS.items():
        progs[name] = go.get(term, [])
    print({k: len(v) for k, v in progs.items()})

    rows = []
    for st in STATES:
        r = rates[rates.state == st].copy()
        r["k_rel"] = r.k_per_h - r.k_per_h.median()
        med_k = r.k_per_h.median()
        for name, gs in progs.items():
            gs_u = {g.upper() for g in gs}
            sub = r[r.gene.isin(gs_u)]
            if len(sub) < 5:
                continue
            rows.append({
                "state": st, "programme": name, "n_genes": len(sub),
                "expression_tpm": sub.t0_tpm.sum(),
                "k_weighted": np.average(sub.k_per_h, weights=sub.t0_tpm),
                "k_rel_weighted": np.average(sub.k_rel, weights=sub.t0_tpm),
                "median_half_life": sub.half_life.median(),
                "state_median_k": med_k,
            })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(L.RESULTS, "turnover_go_programmes.tsv"), sep="\t", index=False)

    print("\nexpression-weighted k_rel (per h; >0 = faster than transcriptome median):")
    print(df.pivot(index="programme", columns="state", values="k_rel_weighted").round(3).to_string())
    print("\nexpression (TPM) of programme genes at t0:")
    print(df.pivot(index="programme", columns="state", values="expression_tpm").round(1).to_string())
    print("\nnumber of programme genes fitted:")
    print(df.pivot(index="programme", columns="state", values="n_genes").to_string())

    print("\nresetting advantage (mean mismatched k_rel - matched k_rel), per h:")
    for name, st_matched in MATCHED.items():
        if st_matched is None:
            continue
        sub = df[df.programme == name].set_index("state")
        if st_matched not in sub.index:
            continue
        mism = [s for s in STATES if s != st_matched and s in sub.index]
        adv = sub.loc[mism, "k_rel_weighted"].mean() - sub.loc[st_matched, "k_rel_weighted"]
        print(f"  {name:12s} matched={st_matched:8s} advantage={adv:+.3f}")


if __name__ == "__main__":
    main()
