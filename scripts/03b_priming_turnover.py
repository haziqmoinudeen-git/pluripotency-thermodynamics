#!/usr/bin/env python3
"""Lineage-primed transcripts are preferentially short-lived in pluripotent mESCs.

Uses WT chase half-lives from GSE153455 and the t0 expression of the same genes.
For each broad GO developmental programme, the median half-life is compared with
that of expression-matched non-programme genes (1,000 draws), which controls for
the strong abundance--stability relationship.

Outputs
-------
results/priming_turnover.tsv
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L


def main():
    hl = pd.read_csv(os.path.join(L.RESULTS, "nmd_half_lives.csv.gz"))
    se = pd.read_csv(os.path.join(L.RESULTS, "nmd_steady_state.csv.gz"))
    wt = hl[(hl.geno == "WT") & (hl.chase_h == 3)][["gene", "half_life"]].drop_duplicates("gene")
    expr = se[se.ko == "Smg5"][["gene", "wt_cpm"]].drop_duplicates("gene")
    d = wt.merge(expr, on="gene").dropna()
    d = d[d.wt_cpm > 0]
    print(f"genes with WT half-life and expression: {len(d)}")

    go = L.load_gmt(os.path.join(L.CACHE, "genesets", "go_bp_2023.gmt"))
    terms = {"Pluripotency(stem-cell)": "Stem Cell Development (GO:0048864)",
             "Endoderm": "Endoderm Development (GO:0007492)",
             "Mesoderm": "Mesoderm Development (GO:0007498)",
             "Ectoderm": "Ectoderm Development (GO:0007398)",
             "Trophectoderm": "Placenta Development (GO:0001890)"}

    # expression deciles
    d = d.sort_values("wt_cpm").reset_index(drop=True)
    d["bin"] = pd.qcut(d.wt_cpm.rank(method="first"), 10, labels=False)
    rng = np.random.default_rng(0)
    rows = []
    for name, term in terms.items():
        gs = {g.upper() for g in go.get(term, [])}
        prog = d[d.gene.isin(gs)]
        if len(prog) < 8:
            continue
        obs = prog.half_life.median()
        wanted = prog.bin.value_counts()
        ctrl = d[~d.gene.isin(gs)]
        by_bin = {b: ctrl[ctrl.bin == b].half_life.values for b in wanted.index}
        null = np.empty(1000)
        for i in range(1000):
            med = []
            for b, n in wanted.items():
                v = by_bin.get(b, np.array([]))
                if len(v):
                    med.append(rng.choice(v, min(n, len(v)), replace=False))
            null[i] = np.median(np.concatenate(med)) if med else np.nan
        null = null[np.isfinite(null)]
        p = (np.sum(null <= obs) + 1) / (len(null) + 1)
        rows.append({"programme": name, "n_programme_genes": len(prog),
                     "median_half_life": obs,
                     "median_expression_cpm": prog.wt_cpm.median(),
                     "matched_null_median": np.median(null),
                     "matched_null_q05": np.quantile(null, 0.05),
                     "empirical_p_shorter": p})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(L.RESULTS, "priming_turnover.tsv"), sep="\t", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
