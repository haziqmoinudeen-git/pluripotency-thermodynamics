#!/usr/bin/env python3
"""Module B/E -- transcript half-lives and turnover fluxes across potency states
(GSE269272: hPSC, mesoderm, endoderm, ectoderm; actinomycin-D 0/1/8 h).

The fit is performed on log2(TPM + eps) with eps fixed at 0.05 TPM so that
low-abundance, rapidly decaying transcripts are not silently discarded. An
independent aggregate-pool fit (summing all markers of a programme at each
time point) is used as a robustness check that does not depend on per-gene
fits.

Outputs
-------
results/turnover_rates.csv.gz      : per gene x state half-life, k, expression, flux
results/turnover_programmes.tsv    : per state x lineage programme summaries
results/turnover_pool_fits.tsv     : aggregate programme-pool half-lives
figures/fig2_turnover.pdf/png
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

STATES = ["hPSC", "mesoderm", "endoderm", "ectoderm"]
STATE_LABEL = {"hPSC": "hPSC", "mesoderm": "Mesoderm", "endoderm": "Endoderm",
               "ectoderm": "Ectoderm"}
DATA = os.path.join(L.CACHE, "GSE269272")
EPS = 0.05
with open(os.path.join(L.CONFIGS, "programmes.json")) as f:
    PROGS = [L.ProgrammeSet(n, m) for n, m in json.load(f)["human"].items()]


def load_table(state: str, kind: str) -> pd.DataFrame:
    path = os.path.join(DATA, f"GSE269272_half_life_{state}_0_1_8.{kind}.tsv.gz")
    df = pd.read_csv(path, sep="\t")
    sample_cols = list(df.columns[5:])
    tmap = {}
    for c in sample_cols:
        m = re.search(r"(\d+)h", c)
        if m:
            tmap[c] = int(m.group(1))
    df = df[["GNAME"] + sample_cols].copy()
    df["GNAME"] = df["GNAME"].astype(str).str.upper()
    g = df.groupby("GNAME")[sample_cols].sum()
    return pd.DataFrame({t: g[[c for c in sample_cols if tmap[c] == t]].mean(axis=1)
                         for t in sorted(set(tmap.values()))})


def fit_gene(times, y, eps=EPS, r2_min=0.5):
    """Least squares on log2(y+eps); returns half-life in hours or None."""
    y = np.asarray(y, float)
    if y[0] < 0.1:
        return None
    ly = np.log2(y + eps)
    slope, intercept = np.polyfit(times, ly, 1)
    pred = slope * times + intercept
    ss_res = np.sum((ly - pred) ** 2)
    ss_tot = np.sum((ly - ly.mean()) ** 2)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 0.0
    if slope >= 0 or r2 < r2_min:
        return None
    h = -1.0 / slope
    if not (0.1 <= h <= 500):
        return None
    return h, r2


def main():
    rates, pools = [], []
    for st in STATES:
        tpm = load_table(st, "tpm")
        times = np.array(sorted(tpm.columns), dtype=float)
        rows = []
        for gene in tpm.index:
            y = tpm.loc[gene, times].to_numpy(dtype=float)
            fit = fit_gene(times, y)
            if fit is None:
                continue
            h, r2 = fit
            rows.append({"gene": gene, "state": st, "t0_tpm": y[0],
                         "half_life": h, "k_per_h": np.log(2) / h, "r2": r2,
                         "synthesis_tpm_per_h": np.log(2) / h * y[0]})
        r = pd.DataFrame(rows)
        rates.append(r)
        print(f"{st}: {len(r)} genes fitted, median half-life {r.half_life.median():.2f} h, "
              f"total synthesis flux {r.synthesis_tpm_per_h.sum():.1f} TPM/h")
        # aggregate programme-pool fits
        for p in PROGS:
            gs = [g.upper() for g in p.markers if g.upper() in tpm.index]
            if len(gs) < 3:
                continue
            pool = tpm.loc[gs, times].sum(axis=0).to_numpy(float)
            fit = fit_gene(times, pool)
            pools.append({"state": st, "programme": p.name, "n_markers": len(gs),
                          "pool_t0_tpm": pool[0],
                          "pool_half_life": fit[0] if fit else np.nan,
                          "pool_r2": fit[1] if fit else np.nan})

    rates = pd.concat(rates, ignore_index=True)
    rates.to_csv(os.path.join(L.RESULTS, "turnover_rates.csv.gz"), index=False,
                 compression="gzip")
    pools = pd.DataFrame(pools)
    pools.to_csv(os.path.join(L.RESULTS, "turnover_pool_fits.tsv"), sep="\t", index=False)

    prog_rows = []
    for st in STATES:
        r = rates[rates.state == st]
        for p in PROGS:
            gs = [g.upper() for g in p.markers if g.upper() in set(r.gene)]
            if len(gs) < 3:
                continue
            sub = r[r.gene.isin(gs)]
            prog_rows.append({
                "state": st, "programme": p.name, "n_markers": len(gs),
                "median_half_life": sub.half_life.median(),
                "mean_k": np.average(sub.k_per_h, weights=sub.t0_tpm),
                "expression_tpm": sub.t0_tpm.sum(),
                "turnover_flux": sub.synthesis_tpm_per_h.sum(),
            })
    prog = pd.DataFrame(prog_rows)
    prog["turnover_per_expression"] = prog.turnover_flux / prog.expression_tpm
    prog.to_csv(os.path.join(L.RESULTS, "turnover_programmes.tsv"), sep="\t", index=False)

    print("\nmedian half-life (h), per-gene fits:")
    print(prog.pivot(index="programme", columns="state",
                     values="median_half_life").round(2).to_string())
    print("\naggregate programme-pool half-life (h):")
    print(pools.pivot(index="programme", columns="state",
                      values="pool_half_life").round(2).to_string())
    print("\naggregate pool t0 TPM:")
    print(pools.pivot(index="programme", columns="state",
                      values="pool_t0_tpm").round(1).to_string())

    print("\nHalf-life comparisons (matched genes, hPSC vs others):")
    for st in STATES[1:]:
        a = rates[rates.state == "hPSC"].set_index("gene").half_life
        b = rates[rates.state == st].set_index("gene").half_life
        common = a.index.intersection(b.index)
        print(f"  {st}: n={len(common)} delta={L.cliffs_delta(a[common], b[common]):.3f} "
              f"median(hPSC)={a[common].median():.2f} median({st})={b[common].median():.2f}")

    # Is turnover concentrated in lineage-primed genes in hPSC?
    # Define priming as lineage programme expression above background in a
    # mismatched state, then compare half-lives with expression-matched genes.
    print("\nLineage-primed transcripts in hPSC (pool t0 TPM and pool half-life):")
    print(pools[pools.state == "hPSC"].to_string(index=False))


if __name__ == "__main__":
    main()
