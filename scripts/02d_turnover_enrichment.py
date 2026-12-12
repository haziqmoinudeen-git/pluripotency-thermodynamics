#!/usr/bin/env python3
"""Functional enrichment of rapid turnover in each potency state.

Genes are ranked by relative decay k_rel = k - median(k). GO Biological
Process terms with >= 10 measured genes are tested for over-representation in
the fastest-turnover quartile (hypergeometric test, Benjamini-Hochberg FDR).
This asks which molecular functions are preferentially erased, rather than
assuming the lineage marker sets a priori.

Outputs
-------
results/turnover_enrichment.tsv
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L

STATES = ["hPSC", "ectoderm", "mesoderm", "endoderm"]


def main():
    rates = pd.read_csv(os.path.join(L.RESULTS, "turnover_rates.csv.gz"))
    go = L.load_gmt(os.path.join(L.CACHE, "genesets", "go_bp_2023.gmt"))
    rows = []
    for st in STATES:
        r = rates[rates.state == st].drop_duplicates("gene").set_index("gene")
        r["k_rel"] = r.k_per_h - r.k_per_h.median()
        bg = set(r.index)
        N = len(bg)
        thr = r.k_rel.quantile(0.75)
        fast = set(r.index[r.k_rel >= thr])
        K = len(fast)
        for term, genes in go.items():
            g = {x.upper() for x in genes} & bg
            if len(g) < 10:
                continue
            k = len(g & fast)
            if k < 3:
                continue
            p = stats.hypergeom.sf(k - 1, N, len(g), K)
            rows.append({"state": st, "term": term, "n_genes": len(g),
                         "n_fast": k, "expected": len(g) * K / N,
                         "fold": (k / len(g)) / (K / N), "p": p,
                         "median_k_rel": r.loc[sorted(g)].k_rel.median()})
    df = pd.DataFrame(rows)
    df["q"] = np.nan
    for st, idx in df.groupby("state").groups.items():
        df.loc[idx, "q"] = multipletests(df.loc[idx, "p"], method="fdr_bh")[1]
    df.to_csv(os.path.join(L.RESULTS, "turnover_enrichment.tsv"), sep="\t", index=False)
    for st in STATES:
        sub = df[(df.state == st) & (df.q < 0.05)].sort_values("p").head(12)
        print(f"\n### {st}: {len(sub)} significant terms (q<0.05), top:")
        for _, x in sub.iterrows():
            print(f"  {x.term[:70]:70s} n={x.n_genes:4d} fold={x.fold:.2f} q={x.q:.2e}")


if __name__ == "__main__":
    main()
