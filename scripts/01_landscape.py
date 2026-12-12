#!/usr/bin/env python3
"""Module A -- developmental information landscape in the hESC->endoderm
time course (GSE75748, Chu et al. 2016).

Outputs
-------
results/landscape_sc_cells.csv.gz : per-cell S_R, programme scores, I_lin, QC
results/landscape_summary.tsv     : per-time-point summaries with bootstrap CIs
figures/fig1_landscape.pdf/png
"""
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L

NET = L.load_omnipath(os.path.join(L.CACHE, "omnipath_interactions.tsv"))
with open(os.path.join(L.CONFIGS, "programmes.json")) as f:
    PROGS = {k: [L.ProgrammeSet(n, m) for n, m in v.items()]
             for k, v in json.load(f).items()}

TCOURSE = os.path.join(L.CACHE, "GSE75748", "GSE75748_sc_time_course_ec.csv.gz")
BULK = os.path.join(L.CACHE, "GSE75748", "GSE75748_bulk_time_course_ec.csv.gz")


def time_from_name(name: str) -> float:
    # e.g. H9.00hb4s_001 -> 0 ; H9.12hb4s_001 -> 12
    import re
    m = re.search(r"(\d+)h", name)
    return float(m.group(1)) if m else np.nan


def qc_and_normalise(counts: pd.DataFrame, min_genes=500):
    lib = counts.sum(axis=0)
    ngenes = (counts > 0).sum(axis=0)
    keep = (ngenes >= min_genes) & (lib > 0)
    c = counts.loc[:, keep]
    c = c.div(c.sum(axis=0), axis=1) * 1e4          # CPM-like
    logc = np.log1p(c)
    return c, logc, pd.DataFrame({"lib_size": lib, "n_genes": ngenes, "keep": keep})


def main():
    counts = L.read_expression_csv_gz(TCOURSE)
    counts = counts.clip(lower=0)
    cpm, logc, qc = qc_and_normalise(counts)
    print(f"cells: {counts.shape[1]}, kept: {qc.keep.sum()}, genes: {counts.shape[0]}")

    # ---- signalling entropy per cell (subsample cells if huge) ----
    # Use all kept cells; each S_R is a few sparse products over ~18k nodes.
    Sr, Sr_null_mean, Sr_null_sd = [], [], []
    rng = np.random.default_rng(0)
    for j, cell in enumerate(cpm.columns):
        x = L.align_expression(cpm[cell], NET)
        s = L.signalling_entropy(x, NET.A)
        Sr.append(s)
        # 30 permutations for a per-cell null
        nz = np.flatnonzero(x > 0)
        vals = x[nz]
        nulls = np.empty(30)
        for b in range(30):
            xp = np.zeros_like(x)
            xp[nz] = rng.permutation(vals)
            nulls[b] = L.signalling_entropy(xp, NET.A)
        Sr_null_mean.append(nulls.mean())
        Sr_null_sd.append(nulls.std(ddof=1))
        if j % 200 == 0:
            print(j, flush=True)
    cells = pd.DataFrame({
        "S_R": Sr, "S_R_null_mean": Sr_null_mean, "S_R_null_sd": Sr_null_sd,
        "lib_size": qc.loc[cpm.columns, "lib_size"].values,
        "n_genes": qc.loc[cpm.columns, "n_genes"].values,
        "time_h": [time_from_name(c) for c in cpm.columns],
    }, index=cpm.columns)
    cells["S_R_z"] = (cells["S_R"] - cells["S_R_null_mean"]) / cells["S_R_null_sd"]

    # ---- programme scores and lineage distribution ----
    z = L.zscore_genes(logc)
    ps = L.programme_scores(z, PROGS["human"])
    li = L.lineage_information(ps, temperature=1.0)
    p = L.lineage_distribution(ps, temperature=1.0)
    p.columns = [f"p_{c}" for c in p.columns]
    # distance from the pluripotent reference (mean distribution of 0 h cells)
    ref = p.loc[cells.time_h == 0].mean()
    dkl = (p * np.log2((p + 1e-12) / (ref + 1e-12))).sum(axis=1)
    out = pd.concat([cells, ps.add_prefix("score_"), p, li, dkl.rename("DKL_from_0h")], axis=1)
    out.to_csv(os.path.join(L.RESULTS, "landscape_sc_cells.csv.gz"), compression="gzip")

    # ---- summary per time point ----
    rows = []
    for t, grp in out.groupby("time_h"):
        r = {"time_h": t, "n_cells": len(grp)}
        for col in ["S_R", "S_R_z", "I_lineage", "DKL_from_0h", "p_Pluripotency",
                    "p_Endoderm", "p_Mesoderm", "p_Ectoderm", "p_Trophectoderm"]:
            lo, hi = L.bootstrap_ci(grp[col].values, stat=np.median)
            r[col + "_median"] = np.nanmedian(grp[col])
            r[col + "_lo"] = lo
            r[col + "_hi"] = hi
        rows.append(r)
    summ = pd.DataFrame(rows).sort_values("time_h")
    summ.to_csv(os.path.join(L.RESULTS, "landscape_summary.tsv"), sep="\t", index=False)
    print(summ[["time_h", "n_cells", "S_R_median", "S_R_z_median", "I_lineage_median",
                "DKL_from_0h_median", "p_Pluripotency_median", "p_Endoderm_median"]].to_string(index=False))

    # ---- safeguards: depth confounding ----
    for col in ["lib_size", "n_genes"]:
        rho, pv = stats.spearmanr(out["S_R"], out[col])
        print(f"S_R vs {col}: Spearman rho={rho:.3f} p={pv:.2e}")
        rho, pv = stats.spearmanr(out["S_R_z"], out[col])
        print(f"S_R_z vs {col}: Spearman rho={rho:.3f} p={pv:.2e}")

    # trend test across time (cells are not independent; report both cell-level
    # and time-point-level Spearman for transparency)
    rho, pv = stats.spearmanr(out["time_h"], out["S_R"])
    print(f"S_R vs time (cell level): rho={rho:.3f} p={pv:.2e}")
    rho, pv = stats.spearmanr(summ["time_h"], summ["S_R_median"])
    print(f"S_R median vs time (time-point level): rho={rho:.3f} p={pv:.3f}")

    # ---- bulk time course ----
    b = L.read_expression_csv_gz(BULK).clip(lower=0)
    bcpm = b.div(b.sum(axis=0), axis=1) * 1e4
    rows = []
    for cell in bcpm.columns:
        x = L.align_expression(bcpm[cell], NET)
        rows.append({"sample": cell, "time_h": time_from_name(cell),
                     "S_R": L.signalling_entropy(x, NET.A)})
    bulk = pd.DataFrame(rows).set_index("sample")
    z = L.zscore_genes(np.log1p(bcpm))
    ps = L.programme_scores(z, PROGS["human"])
    li = L.lineage_information(ps, temperature=1.0)
    pp = L.lineage_distribution(ps, temperature=1.0)
    # the bulk time course starts at 12 h: use the earliest sampled state as
    # the pluripotent reference so that D_KL measures divergence over time
    tmin = bulk.time_h.min()
    ref = pp.loc[bulk.time_h == tmin].mean()
    bulk = pd.concat([bulk, ps.add_prefix("score_"), li, pp.add_prefix("p_")], axis=1)
    bulk["DKL_from_mean"] = (pp * np.log2((pp + 1e-12) / (ref + 1e-12))).sum(axis=1)
    bulk.to_csv(os.path.join(L.RESULTS, "landscape_bulk.csv"))
    def tname(i):
        m = re.search(r"(\d+)h", i)
        return float(m.group(1)) if m else np.nan
    print(bulk.assign(time=[tname(i) for i in bulk.index])[
        ["time", "S_R", "I_lineage", "p_Pluripotency", "p_Endoderm"]].sort_values("time").to_string())


if __name__ == "__main__":
    main()
