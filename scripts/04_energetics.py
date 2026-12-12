#!/usr/bin/env python3
"""Quantitative biochemical energetic model of transcript turnover.

Three scales are kept strictly separate:

1. FUNDAMENTAL FLOOR. Landauer: k_B T ln2 = 2.968e-21 J per bit at 310.15 K.
   For an erasure flux J bits/s the dissipative floor is P = k_B T ln2 J.

2. BIOCHEMICAL COST (parameterised estimate, not a measurement).
   Per nucleotide of mRNA synthesised:
       NTP incorporation (NTP -> NMP + PPi)        2 ATP-equivalents
       NTP production (de novo/salvage)            1-2 ATP-equivalents
   => 3-4 ATP-equivalents per nt (baseline 4, optimistic 3, inclusive of
   degradation 4-5). Per transcript of length L: 4L ATP.
   Absolute per-cell demand additionally needs the mRNA molecules per cell
   M_total (baseline 2e5; sensitivity 1e5-4e5).
   With those, synthesis flux = k_g M_g and ATP demand = sum k_g M_g L_g c_nt.

3. RELATIVE-ABUNDANCE PROXY (no M_total, no length).
   Fraction of total synthesis flux carried by a gene set:
       phi(S) = sum_{g in S} k_g E_g / sum_g k_g E_g
   and turnover per stored expression k_eff = sum k E / sum E.
   These are the assumptions-free quantities and the ones used for
   cross-state effect sizes.

Measured ATP production is NOT available in the selected datasets; no
denominator of measured cellular expenditure is claimed. The O2/glucose
equivalents are stoichiometric conversions of the computed ATP demand.

Outputs
-------
results/energetics_summary.tsv
results/energetics_assumptions.tsv
results/energetics_units.tsv
results/lineage_flux_fractions.tsv
results/metabolic_proxies.tsv
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L

STATES = ["hPSC", "mesoderm", "endoderm", "ectoderm"]
M_TOTAL = 200_000.0
ATP_PER_NT = 4.0
ATP_DEG_PER_NT = 0.0
GO_UNIONS = {
    "Endoderm": ["Endoderm Development (GO:0007492)", "Endoderm Formation (GO:0001706)",
                 "Endodermal Cell Differentiation (GO:0035987)"],
    "Mesoderm": ["Mesoderm Development (GO:0007498)", "Mesoderm Formation (GO:0001707)",
                 "Mesodermal Cell Differentiation (GO:0048333)"],
    "Ectoderm": ["Ectoderm Development (GO:0007398)", "Neural Tube Development (GO:0021915)"],
    "Trophectoderm": ["Placenta Development (GO:0001890)",
                      "Embryonic Placenta Development (GO:0001892)"],
}


def gene_lengths() -> pd.Series:
    """Median exon length per gene symbol from UCSC refGene hg38."""
    df = pd.read_csv(os.path.join(L.CACHE, "refGene_hg38.txt.gz"), sep="\t",
                     header=None, usecols=[1, 9, 10, 12],
                     names=["tx", "exonStarts", "exonEnds", "symbol"])
    lens = []
    for sym, es, ee in zip(df.symbol, df.exonStarts, df.exonEnds):
        s = np.array([int(v) for v in str(es).rstrip(",").split(",") if v])
        e = np.array([int(v) for v in str(ee).rstrip(",").split(",") if v])
        if len(s) and len(s) == len(e):
            lens.append((sym.upper(), float((e - s).sum())))
    return pd.DataFrame(lens, columns=["gene", "exon_len"]).groupby("gene").exon_len.median()


def main():
    rates = pd.read_csv(os.path.join(L.RESULTS, "turnover_rates.csv.gz"))
    lengths = gene_lengths()
    rates["length_nt"] = rates.gene.map(lengths)
    rates = rates.dropna(subset=["length_nt"])
    print(f"genes with length: {rates.gene.nunique()}")

    # ---------- 1/2: absolute per-cell accounting (parameterised) ----------
    rows = []
    for st in STATES:
        r = rates[rates.state == st].copy()
        r["molecules"] = r.t0_tpm / r.t0_tpm.sum() * M_TOTAL
        r["synth_mol_per_h"] = r.k_per_h * r.molecules
        r["atp_per_h"] = r.synth_mol_per_h * r.length_nt * (ATP_PER_NT + ATP_DEG_PER_NT)
        r["bits_per_h"] = r.synth_mol_per_h          # one binary record per reset
        r["landauer_j_per_h"] = r.bits_per_h * L.KT_LN2
        rows.append({"state": st, "n_genes": len(r),
                     "median_half_life_h": r.half_life.median(),
                     "effective_lifetime_h": r.t0_tpm.sum() / (r.k_per_h * r.t0_tpm).sum(),
                     "synth_mol_per_cell_h": r.synth_mol_per_h.sum(),
                     "total_atp_per_cell_h": r.atp_per_h.sum(),
                     "total_landauer_j_per_cell_h": r.landauer_j_per_h.sum(),
                     "atp_per_stored_tpm": r.atp_per_h.sum() / r.t0_tpm.sum(),
                     "median_length_nt": r.length_nt.median(),
                     "biochemical_over_landauer": (r.atp_per_h.sum() * L.atp_energy_j()) /
                                                   r.landauer_j_per_h.sum()})
    summ = pd.DataFrame(rows)
    summ["o2_equiv_per_cell_h"] = summ.total_atp_per_cell_h / 5.0
    summ["glucose_equiv_per_cell_h"] = summ.total_atp_per_cell_h / 36.0
    summ.to_csv(os.path.join(L.RESULTS, "energetics_summary.tsv"), sep="\t", index=False)
    pd.set_option("display.width", 220)
    print(summ.round(3).to_string(index=False))

    # ---------- sensitivity ----------
    sens = []
    sub = rates[rates.state == "hPSC"]
    for m in [100_000, 200_000, 400_000]:
        mol = sub.t0_tpm / sub.t0_tpm.sum() * m
        for a in [3, 4]:
            for d in [0, 1]:
                atp = (sub.k_per_h * mol * sub.length_nt).sum() * (a + d)
                sens.append({"m_tot": m, "atp_per_nt": a, "atp_deg_per_nt": d,
                             "hPSC_atp_per_cell_h": atp,
                             "hPSC_synth_mol_per_h": (sub.k_per_h * mol).sum()})
    sens = pd.DataFrame(sens)
    sens.to_csv(os.path.join(L.RESULTS, "energetics_assumptions.tsv"), sep="\t", index=False)
    print("\nsensitivity (hPSC):", sens.hPSC_atp_per_cell_h.min(), "to",
          sens.hPSC_atp_per_cell_h.max(), "ATP/cell/h")

    # ---------- 3: assumptions-free relative proxies ----------
    go = L.load_gmt(os.path.join(L.CACHE, "genesets", "go_bp_2023.gmt"))
    with open(os.path.join(L.CONFIGS, "programmes.json")) as f:
        hand = json.load(f)["human"]
    progs = {f"markers:{k}": {g.upper() for g in v} for k, v in hand.items()}
    for name, terms in GO_UNIONS.items():
        s = set()
        for t in terms:
            s |= {g.upper() for g in go.get(t, [])}
        progs[f"GO:{name}"] = s
    flux_rows = []
    for st in STATES:
        r = rates[rates.state == st]
        total = (r.k_per_h * r.t0_tpm).sum()
        for name, gs in progs.items():
            sub = r[r.gene.isin(gs)]
            if len(sub) < 5:
                continue
            flux_rows.append({"state": st, "programme": name, "n_genes": len(sub),
                              "flux_fraction": (sub.k_per_h * sub.t0_tpm).sum() / total,
                              "expression_fraction": sub.t0_tpm.sum() / r.t0_tpm.sum(),
                              "k_eff_programme": (sub.k_per_h * sub.t0_tpm).sum() / sub.t0_tpm.sum(),
                              "k_eff_state": total / r.t0_tpm.sum()})
    flux = pd.DataFrame(flux_rows)
    flux["turnover_enrichment"] = flux.flux_fraction / flux.expression_fraction
    flux.to_csv(os.path.join(L.RESULTS, "lineage_flux_fractions.tsv"), sep="\t", index=False)
    print("\nturnover enrichment (flux fraction / expression fraction):")
    print(flux.pivot(index="programme", columns="state", values="turnover_enrichment").round(2).to_string())

    # ---------- explicit unit table ----------
    kb, atp = L.KT_LN2, L.atp_energy_j()
    med_len = float(rates.length_nt.median())
    units = pd.DataFrame([
        {"quantity": "Landauer floor", "value": kb, "unit": "J per bit",
         "formula": "k_B T ln2, T=310.15 K"},
        {"quantity": "ATP free energy", "value": atp, "unit": "J per ATP",
         "formula": "50 kJ/mol / N_A"},
        {"quantity": "bits per ATP at floor", "value": atp / kb, "unit": "bits",
         "formula": "dG_ATP / (k_B T ln2)"},
        {"quantity": "median transcript length", "value": med_len, "unit": "nt",
         "formula": "UCSC refGene hg38 exon length"},
        {"quantity": "ATP per transcript", "value": med_len * ATP_PER_NT, "unit": "ATP",
         "formula": "4 x L"},
        {"quantity": "transcript energy", "value": med_len * ATP_PER_NT * atp, "unit": "J",
         "formula": "4 L dG_ATP"},
        {"quantity": "biochemical/floor (1 bit)", "value": med_len * ATP_PER_NT * atp / kb,
         "unit": "dimensionless", "formula": "4 L dG_ATP / (k_B T ln2)"},
        {"quantity": "biochemical/floor (log2 14721 bits)", "value": med_len * ATP_PER_NT * atp / (kb * np.log2(14721)),
         "unit": "dimensionless", "formula": "identity information"},
    ])
    units.to_csv(os.path.join(L.RESULTS, "energetics_units.tsv"), sep="\t", index=False)
    print("\nunit audit:")
    print(units.to_string(index=False))

    # ---------- metabolic expression proxies (NOT measured expenditure) ----------
    terms = {"Glycolysis": "Glycolytic Process (GO:0006096)",
             "OxPhos": "Oxidative Phosphorylation (GO:0006119)",
             "Proteasome": "Ubiquitin-dependent Protein Catabolic Process (GO:0043161)",
             "Chaperone": "Protein Folding (GO:0006457)"}
    out = []
    for st in STATES:
        r = rates[rates.state == st]
        for name, term in terms.items():
            gs = {g.upper() for g in go.get(term, [])}
            sub = r[r.gene.isin(gs)]
            if len(sub) < 5:
                continue
            out.append({"state": st, "programme": name, "n_genes": len(sub),
                        "expression_tpm": sub.t0_tpm.sum(),
                        "median_half_life_h": sub.half_life.median()})
    met = pd.DataFrame(out)
    met.to_csv(os.path.join(L.RESULTS, "metabolic_proxies.tsv"), sep="\t", index=False)
    print("\nmetabolic expression proxies (NOT measured expenditure):")
    print(met.pivot(index="programme", columns="state", values="expression_tpm").round(1).to_string())


if __name__ == "__main__":
    main()
