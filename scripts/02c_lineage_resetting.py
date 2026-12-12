#!/usr/bin/env python3
"""Lineage-programme transcripts turn over faster in pluripotent cells.

For every transcript measured in hPSC and in a differentiated state, the
paired decay-rate difference dk = k_hPSC - k_state is computed. Programme
genes (hand-curated markers and broad GO unions) are compared with
expression-matched non-programme genes, so that the comparison is not driven
by the strong abundance--stability relationship or by the global hPSC shift.

Outputs
-------
results/lineage_resetting.tsv
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L

STATES = ["ectoderm", "mesoderm", "endoderm"]
GO_UNIONS = {
    "Endoderm": ["Endoderm Development (GO:0007492)", "Endoderm Formation (GO:0001706)",
                 "Endodermal Cell Differentiation (GO:0035987)",
                 "Endodermal Cell Fate Commitment (GO:0001711)"],
    "Mesoderm": ["Mesoderm Development (GO:0007498)", "Mesoderm Formation (GO:0001707)",
                 "Mesodermal Cell Differentiation (GO:0048333)",
                 "Mesodermal Cell Fate Commitment (GO:0001710)",
                 "Mesoderm Morphogenesis (GO:0048332)"],
    "Ectoderm": ["Ectoderm Development (GO:0007398)",
                 "Neural Precursor Cell Proliferation (GO:0061351)",
                 "Neural Tube Development (GO:0021915)"],
    "Trophectoderm": ["Placenta Development (GO:0001890)",
                      "Embryonic Placenta Development (GO:0001892)",
                      "Trophoblast Giant-Cell Differentiation (GO:0001893)"],
}


def main():
    rates = pd.read_csv(os.path.join(L.RESULTS, "turnover_rates.csv.gz"))
    go = L.load_gmt(os.path.join(L.CACHE, "genesets", "go_bp_2023.gmt"))
    with open(os.path.join(L.CONFIGS, "programmes.json")) as f:
        hand = json.load(f)["human"]

    progs = {}
    for name, markers in hand.items():
        progs[f"markers:{name}"] = {m.upper() for m in markers}
    for name, terms in GO_UNIONS.items():
        s = set()
        for t in terms:
            s |= {g.upper() for g in go.get(t, [])}
        if s:
            progs[f"GO:{name}"] = s
    # pluripotency union
    s = {m.upper() for m in hand["Pluripotency"]} | {g.upper() for g in go.get("Stem Cell Population Maintenance (GO:0019827)", [])}
    progs["GO:Pluripotency"] = s
    print({k: len(v) for k, v in progs.items()})

    wide = rates.pivot_table(index="gene", columns="state", values="k_per_h", aggfunc="first")
    expr = rates.pivot_table(index="gene", columns="state", values="t0_tpm", aggfunc="first")
    rng = np.random.default_rng(0)
    rows = []
    for st in STATES:
        if st not in wide.columns or "hPSC" not in wide.columns:
            continue
        d = pd.DataFrame({"k_pluri": wide["hPSC"], "k_state": wide[st],
                          "e_pluri": expr["hPSC"], "e_state": expr[st]}).dropna()
        d["dk"] = d.k_pluri - d.k_state
        d["e_mean"] = np.sqrt(d.e_pluri.clip(lower=1e-3) * d.e_state.clip(lower=1e-3))
        d["bin"] = pd.qcut(d.e_mean.rank(method="first"), 10, labels=False)
        print(f"\n{st}: {len(d)} paired transcripts, median dk = {d.dk.median():.3f} /h")
        for name, gs in progs.items():
            sub = d[d.index.isin(gs)]
            if len(sub) < 8:
                continue
            ctrl = d[~d.index.isin(gs)]
            obs = sub.dk.median()
            wanted = sub.bin.value_counts()
            by_bin = {b: ctrl[ctrl.bin == b].dk.values for b in wanted.index}
            null = []
            for _ in range(500):
                v = []
                for b, n in wanted.items():
                    arr = by_bin.get(b, np.array([]))
                    if len(arr):
                        v.append(rng.choice(arr, min(n, len(arr)), replace=False))
                if v:
                    null.append(np.median(np.concatenate(v)))
            null = np.array(null)
            p = (np.sum(null >= obs) + 1) / (len(null) + 1)
            rows.append({"state": st, "programme": name, "n_genes": len(sub),
                         "median_dk": obs, "matched_null_median": np.median(null),
                         "excess_dk": obs - np.median(null), "p_excess": p,
                         "median_expression": sub.e_mean.median()})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(L.RESULTS, "lineage_resetting.tsv"), sep="\t", index=False)
    print("\nexcess dk (programme minus expression-matched control), per h:")
    print(out.pivot(index="programme", columns="state", values="excess_dk").round(3).to_string())
    print("\np-values:")
    print(out.pivot(index="programme", columns="state", values="p_excess").round(3).to_string())


if __name__ == "__main__":
    main()
