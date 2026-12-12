#!/usr/bin/env python3
"""Mechanistic development of the rapid-turnover transcriptional-regulator result.

1. Sub-classes of the fastest-turnover regulators are compared with
   expression-decile-matched controls (excess k_rel, empirical p).
2. The 30 fastest transcriptional regulators in hPSC are tabulated with their
   half-life and functional annotation.
3. Whether fast-turnover regulators are the ones that are induced during
   endoderm differentiation (GSE75748 bulk time course) is tested.

Outputs
-------
results/regulator_classes.tsv
results/regulator_top_tfs.tsv
results/regulator_induction.tsv
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L

CLASSES = {
    "RNA Pol II regulators": "Regulation Of Transcription By RNA Polymerase II (GO:0006357)",
    "Chromatin organisation": "Chromatin Organization (GO:0006325)",
    "Chromatin remodelling": "Chromatin Remodeling (GO:0006338)",
    "Histone modification": "Histone Modification (GO:0016570)",
    "Histone methylation": "Histone Methylation (GO:0016571)",
    "Histone acetylation": "Histone Acetylation (GO:0016573)",
    "DNA methylation": "DNA Methylation (GO:0006306)",
    "Protein polyubiquitination": "Protein Polyubiquitination (GO:0000209)",
    "Cell-fate commitment regulation": "Regulation Of Cell Fate Commitment (GO:0010453)",
    "Cell-fate specification regulation": "Regulation Of Cell Fate Specification (GO:0042659)",
}
LINEAGE_TERMS = ["Endoderm Development (GO:0007492)",
                 "Mesoderm Development (GO:0007498)",
                 "Ectoderm Development (GO:0007398)"]


def matched_excess(d, gs, rng, n_draw=500):
    sub = d[d.index.isin(gs)]
    if len(sub) < 5:
        return None
    ctrl = d[~d.index.isin(gs)]
    obs = sub.k_rel.median()
    wanted = sub.bin.value_counts()
    by_bin = {b: ctrl[ctrl.bin == b].k_rel.values for b in wanted.index}
    null = []
    for _ in range(n_draw):
        v = []
        for b, n in wanted.items():
            arr = by_bin.get(b, np.array([]))
            if len(arr):
                v.append(rng.choice(arr, min(n, len(arr)), replace=False))
        if v:
            null.append(np.median(np.concatenate(v)))
    null = np.array(null)
    p = (np.sum(null >= obs) + 1) / (len(null) + 1)
    return dict(n_genes=len(sub), median_k_rel=obs,
                matched_null_median=float(np.median(null)),
                excess_k_rel=obs - float(np.median(null)), p_excess=p,
                median_expression_tpm=sub.t0_tpm.median())


def main():
    rates = pd.read_csv(os.path.join(L.RESULTS, "turnover_rates.csv.gz"))
    go = L.load_gmt(os.path.join(L.CACHE, "genesets", "go_bp_2023.gmt"))
    hp = rates[rates.state == "hPSC"].drop_duplicates("gene").set_index("gene")
    hp["k_rel"] = hp.k_per_h - hp.k_per_h.median()
    hp["bin"] = pd.qcut(hp.t0_tpm.rank(method="first"), 10, labels=False)
    rng = np.random.default_rng(0)

    rows = []
    for name, term in CLASSES.items():
        gs = {g.upper() for g in go.get(term, [])}
        r = matched_excess(hp, gs, rng)
        if r:
            rows.append({"class": name, "go_term": term, **r})
    classes = pd.DataFrame(rows).sort_values("excess_k_rel", ascending=False)
    classes.to_csv(os.path.join(L.RESULTS, "regulator_classes.tsv"), sep="\t", index=False)
    print(classes.round(3).to_string(index=False))

    # fastest RNA Pol II regulators
    regs = {g.upper() for g in go.get(CLASSES["RNA Pol II regulators"], [])}
    top = hp[hp.index.isin(regs)].sort_values("k_rel", ascending=False).head(30).copy()
    def annotate(g):
        tags = []
        for name, term in CLASSES.items():
            if name == "RNA Pol II regulators":
                continue
            if g in {x.upper() for x in go.get(term, [])}:
                tags.append(name)
        return "; ".join(tags) if tags else "-"
    top["annotation"] = [annotate(g) for g in top.index]
    top = top[["t0_tpm", "half_life", "k_per_h", "k_rel", "annotation"]].reset_index()
    top.to_csv(os.path.join(L.RESULTS, "regulator_top_tfs.tsv"), sep="\t", index=False)
    print("\nfastest regulators:")
    print(top.head(15).round(3).to_string(index=False))

    # induction during endoderm differentiation (bulk GSE75748)
    bulk = L.read_expression_csv_gz(os.path.join(L.CACHE, "GSE75748",
                                                 "GSE75748_bulk_time_course_ec.csv.gz")).clip(lower=0)
    t = np.array([float(__import__("re").search(r"(\d+)h", i).group(1)) for i in bulk.columns])
    cpm = bulk.div(bulk.sum(0), axis=1) * 1e4
    expr = np.log1p(cpm.to_numpy(dtype=float)).T
    genes = pd.Index([str(g).upper() for g in bulk.index])
    ok = genes.isin(hp.index) & ~genes.duplicated()
    genes = genes[ok]
    expr = expr[:, ok]
    # per-gene slope over time
    tc = t - t.mean()
    slope = (expr - expr.mean(0)).T @ tc / (tc @ tc)
    ind = pd.Series(slope, index=genes)

    fast = set(hp.index[(hp.k_rel >= hp.k_rel.quantile(0.75)) & hp.index.isin(regs)])
    all_reg = set(hp.index) & regs
    slow = all_reg - fast
    out = []
    for name, gs in [("fast regulators (top quartile)", fast),
                     ("slow regulators (other quartiles)", slow),
                     ("all Pol II regulators", all_reg)]:
        g = ind[ind.index.isin(gs)]
        if len(g) >= 5:
            out.append({"set": name, "n": len(g), "median_induction_slope": g.median()})
    # matched control for fast regulators
    sub = hp.loc[sorted(fast & set(hp.index))]
    ctrl = hp.loc[sorted(set(hp.index) - regs)]
    wanted = sub.bin.value_counts()
    by_bin = {b: ctrl[ctrl.bin == b].index.values for b in wanted.index}
    null = []
    for _ in range(500):
        idx = []
        for b, n in wanted.items():
            arr = by_bin.get(b, np.array([]))
            if len(arr):
                idx += list(rng.choice(arr, min(n, len(arr)), replace=False))
        g = ind[ind.index.isin(idx)]
        if len(g):
            null.append(g.median())
    null = np.array(null)
    obs = ind[ind.index.isin(fast)].median()
    out.append({"set": "fast regulators vs matched controls", "n": int(len(fast & set(ind.index))),
                "median_induction_slope": obs,
                "matched_null_median": float(np.median(null)),
                "p": float((np.sum(null >= obs) + 1) / (len(null) + 1))})
    # magnitude of change (responsiveness), same matching
    absind = ind.abs()
    obs_abs = absind[absind.index.isin(fast)].median()
    null_abs = []
    for _ in range(500):
        idx = []
        for b, n in wanted.items():
            arr = by_bin.get(b, np.array([]))
            if len(arr):
                idx += list(rng.choice(arr, min(n, len(arr)), replace=False))
        g = absind[absind.index.isin(idx)]
        if len(g):
            null_abs.append(g.median())
    null_abs = np.array(null_abs)
    out.append({"set": "fast regulators vs matched controls (|slope|)",
                "n": int(len(fast & set(absind.index))),
                "median_induction_slope": obs_abs,
                "matched_null_median": float(np.median(null_abs)),
                "p": float((np.sum(null_abs >= obs_abs) + 1) / (len(null_abs) + 1))})
    ind_df = pd.DataFrame(out)
    ind_df.to_csv(os.path.join(L.RESULTS, "regulator_induction.tsv"), sep="\t", index=False)
    print("\ninduction during endoderm differentiation (log-expression per h):")
    print(ind_df.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
