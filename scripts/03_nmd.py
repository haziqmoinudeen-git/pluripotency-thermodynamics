#!/usr/bin/env python3
"""Module D -- loss of NMD/RNA-surveillance in mouse ESCs
(GSE153455: WT, Smg5 KO, Smg6 KO; 4sU pulse + 0/3/6 h uridine chase).

Two questions:
  (1) does the perturbation accumulate lineage-programme transcripts at steady
      state (t0, unlabelled)?
  (2) are lineage transcripts stabilised (longer half-life) when NMD is lost?

ReadCount = total reads per gene/sample; TcReadCount = T>C reads (labelled
fraction proxy). The labelled fraction f(t)=Tc/Read is normalised to the
4sU pulse sample f0 of the same genotype to absorb conversion efficiency.

Outputs
-------
results/nmd_steady_state.csv.gz
results/nmd_half_lives.csv.gz
results/nmd_programmes.tsv
"""
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L

PATH = os.path.join(L.CACHE, "GSE153455_counts.txt.gz")
with open(os.path.join(L.CONFIGS, "programmes.json")) as f:
    PROGS = [L.ProgrammeSet(n, m) for n, m in json.load(f)["mouse"].items()]


def load():
    with gzip.open(PATH, "rt") as f:
        names = f.readline().rstrip("\n").split("\t")
        subs = f.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in f]
    # sample name for each triple start
    triples = []
    for i in range(3, len(subs), 3):
        s = names[i].strip() if i < len(names) else ""
        triples.append((s, i))
    # genotype / condition / rep
    meta = {}
    for s, i in triples:
        m = s.replace(" rep", "|").split("|")
        cond = m[0].strip()
        rep = m[1] if len(m) > 1 else "1"
        geno = "WT" if cond.startswith("WT") else ("Smg5" if "Smg5" in cond else "Smg6")
        time = "t0" if "t0" in cond else ("4SU" if "4SU" in cond else
                                          ("3h" if "3h" in cond else "6h"))
        meta[i] = (s, geno, time, rep)
    genes = [r[2] for r in rows]
    df = pd.DataFrame({"gene": genes})
    for i, (s, geno, time, rep) in meta.items():
        df[f"{geno}_{time}_{rep}_read"] = pd.to_numeric(
            pd.Series([r[i + 1] for r in rows]), errors="coerce").fillna(0).values
        df[f"{geno}_{time}_{rep}_tc"] = pd.to_numeric(
            pd.Series([r[i + 2] for r in rows]), errors="coerce").fillna(0).values
    df["gene"] = df.gene.astype(str).str.upper()
    g = df.groupby("gene").sum(numeric_only=True)
    return g


def main():
    g = load()
    # ---- steady state at t0 ----
    t0 = g[[c for c in g.columns if "_t0_" in c and c.endswith("_read")]]
    t0_meta = pd.Series({c: c.split("_")[0] for c in t0.columns})
    cpm = t0.div(t0.sum(axis=0), axis=1) * 1e6
    wt = cpm.loc[:, t0_meta == "WT"].mean(axis=1)
    rows = []
    for ko in ["Smg5", "Smg6"]:
        ko_mean = cpm.loc[:, t0_meta == ko].mean(axis=1)
        ok = (wt > 1) | (ko_mean > 1)
        lfc = np.log2((ko_mean + 1) / (wt + 1))
        tt = stats.ttest_ind(np.log2(cpm.loc[ok, t0_meta == "WT"] + 1),
                             np.log2(cpm.loc[ok, t0_meta == ko] + 1), axis=1)
        rows.append(pd.DataFrame({"gene": cpm.index[ok], "ko": ko,
                                  "wt_cpm": wt[ok].values,
                                  "ko_cpm": ko_mean[ok].values,
                                  "log2FC": lfc[ok].values, "pval": tt.pvalue}))
    se = pd.concat(rows, ignore_index=True)
    se.to_csv(os.path.join(L.RESULTS, "nmd_steady_state.csv.gz"), index=False,
              compression="gzip")

    # ---- half lives from chase ----
    hl_rows = []
    for geno in ["WT", "Smg5", "Smg6"]:
        def mean_metric(cond, metric):
            cols = [c for c in g.columns if c.startswith(f"{geno}_{cond}_") and c.endswith(metric)]
            return g[cols].mean(axis=1)
        f0 = mean_metric("4SU", "_tc") / (mean_metric("4SU", "_read") + 1)
        reads = {t: mean_metric(t, "_read") for t in ["3h", "6h"]}
        for t, hrs in [("3h", 3.0), ("6h", 6.0)]:
            tc = mean_metric(t, "_tc")
            f = tc / (reads[t] + 1)
            good = (reads[t] >= 200) & (f0 > 1e-3) & (f > 0) & (f < f0)
            k = -np.log(f[good] / f0[good]) / hrs
            hl_rows.append(pd.DataFrame({"gene": f[good].index, "geno": geno,
                                         "chase_h": hrs, "k_per_h": k.values,
                                         "half_life": (np.log(2) / k).values}))
    hl = pd.concat(hl_rows, ignore_index=True)
    hl.to_csv(os.path.join(L.RESULTS, "nmd_half_lives.csv.gz"), index=False,
              compression="gzip")

    # ---- programme summaries ----
    out = []
    for p in PROGS:
        gs = [m.upper() for m in p.markers if m.upper() in g.index]
        if len(gs) < 3:
            continue
        row = {"programme": p.name, "n_markers": len(gs)}
        for ko in ["Smg5", "Smg6"]:
            s = se[(se.ko == ko) & se.gene.isin(gs)]
            row[f"{ko}_median_log2FC"] = s.log2FC.median()
            row[f"{ko}_n"] = len(s)
        for geno in ["WT", "Smg5", "Smg6"]:
            h = hl[(hl.geno == geno) & hl.gene.isin(gs)]
            row[f"{geno}_median_half_life"] = h.half_life.median()
        out.append(row)
    prog = pd.DataFrame(out)
    prog.to_csv(os.path.join(L.RESULTS, "nmd_programmes.tsv"), sep="\t", index=False)
    print(prog.round(3).to_string(index=False))

    # ---- broad GO programmes (better coverage) ----
    go = L.load_gmt(os.path.join(L.CACHE, "genesets", "go_bp_2023.gmt"))
    go_terms = {"Pluripotency(stem-cell)": "Stem Cell Development (GO:0048864)",
                "Endoderm": "Endoderm Development (GO:0007492)",
                "Mesoderm": "Mesoderm Development (GO:0007498)",
                "Ectoderm": "Ectoderm Development (GO:0007398)",
                "Trophectoderm": "Placenta Development (GO:0001890)"}
    go_rows = []
    for name, term in go_terms.items():
        gs = {g.upper() for g in go.get(term, [])}
        row = {"programme": name, "n_set": len(gs)}
        for ko in ["Smg5", "Smg6"]:
            sub = se[(se.ko == ko) & se.gene.isin(gs)]
            row[f"{ko}_n"] = len(sub)
            row[f"{ko}_median_log2FC"] = sub.log2FC.median() if len(sub) else np.nan
        for geno in ["WT", "Smg5", "Smg6"]:
            h = hl[(hl.geno == geno) & (hl.chase_h == 3) & hl.gene.isin(gs)]
            row[f"{geno}_median_half_life"] = h.half_life.median() if len(h) else np.nan
        go_rows.append(row)
    gdf = pd.DataFrame(go_rows)
    gdf.to_csv(os.path.join(L.RESULTS, "nmd_go_programmes.tsv"), sep="\t", index=False)
    print("\nGO programmes:")
    print(gdf.round(3).to_string(index=False))

    # global NMD effect sizes
    print("\nSteady-state log2FC (KO/WT), all genes:")
    for ko in ["Smg5", "Smg6"]:
        s = se[se.ko == ko]
        print(f"  {ko}: median={s.log2FC.median():.3f}, "
              f"frac |log2FC|>0.5 = {(s.log2FC.abs() > 0.5).mean():.3f}, n={len(s)}")
    print("\nHalf-lives by genotype (median over genes, 3 h chase):")
    print(hl[hl.chase_h == 3].groupby("geno").half_life.describe()[["count", "25%", "50%", "75%"]].round(2).to_string())

    # matched-gene WT vs KO half-life comparison
    for ko in ["Smg5", "Smg6"]:
        a = hl[(hl.geno == "WT") & (hl.chase_h == 3)].set_index("gene").half_life
        b = hl[(hl.geno == ko) & (hl.chase_h == 3)].set_index("gene").half_life
        common = a.index.intersection(b.index)
        print(f"WT vs {ko} matched half-life: n={len(common)} "
              f"delta={L.cliffs_delta(a[common], b[common]):.3f} "
              f"median WT={a[common].median():.2f} {ko}={b[common].median():.2f}")


if __name__ == "__main__":
    main()
