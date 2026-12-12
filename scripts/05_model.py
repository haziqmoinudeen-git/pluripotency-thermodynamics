#!/usr/bin/env python3
"""Minimal stochastic record model and Landauer accounting.

Single record:   0 <-> 1 with write rate alpha and reset rate beta.
  p1 = alpha/(alpha+beta),  R = N alpha beta/(alpha+beta),
  stored bits = N h(p1),  turnover per stored bit = R/(N h(p1)).

Multiple competing programmes j = 1..K (extension):
  each programme has n_j records, written at alpha_j, reset at beta_j.
  p_j = alpha_j/(alpha_j+beta_j)
  active-record distribution q_j proportional to n_j p_j
  stored specificity  I = log2 K - H(q)
  total reset flux    R = sum_j n_j beta_j p_j
For a shared reset capacity beta >> alpha_j, q_j -> n_j alpha_j / sum(n alpha)
and R -> sum_j n_j alpha_j (the total write flux): specificity can be low while
the reset flux is near maximal -- the multi-programme version of the central
observation.

Outputs
-------
results/model_grid.tsv, results/model_summary.tsv, results/model_multi.tsv
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itp_lib as L

N = 1000.0


def multi_programme(alphas, betas, ns):
    alphas = np.asarray(alphas, float)
    betas = np.asarray(betas, float)
    ns = np.asarray(ns, float)
    p = alphas / (alphas + betas)
    w = ns * p
    q = w / w.sum()
    H = -np.sum(q * np.log2(q))
    I = np.log2(len(q)) - H
    R = float(np.sum(ns * betas * p))
    return {"q_max": float(q.max()), "I_specificity": float(I), "R": R,
            "write_flux": float(np.sum(ns * alphas))}


def main():
    # ---------- single record grid ----------
    alphas = np.logspace(-2, 1, 40)
    betas = np.logspace(-2, 1, 40)
    rows = []
    for a in alphas:
        for b in betas:
            m = L.record_model(a, b, N=N)
            land_w = L.landauer_power(m["R"] / 3600.0)      # records/s x 1 bit
            atp_w = m["R"] / 3600.0 * L.atp_energy_j()      # one ATP per reset
            rows.append({"alpha": a, "beta": b, "p1": m["p1"], "R_per_h": m["R"],
                         "stored_bits": m["stored_bits"],
                         "bits_per_reset": m["bits_per_reset_ensemble"],
                         "turnover_per_bit": m["turnover_per_bit"],
                         "landauer_W": land_w, "atp_W": atp_w,
                         "atp_over_landauer": atp_w / land_w})
    grid = pd.DataFrame(rows)
    grid.to_csv(os.path.join(L.RESULTS, "model_grid.tsv"), sep="\t", index=False)

    # ---------- multi-programme trajectory ----------
    # three programmes with equal record numbers and unequal write rates;
    # reset capacity is swept from weak (storage) to strong (turnover).
    alphas3 = np.array([0.30, 0.15, 0.05])   # h^{-1}
    ns3 = np.array([300.0, 300.0, 400.0])
    mrows = []
    for b in np.logspace(-2, 2, 120):
        m = multi_programme(alphas3, np.full(3, b), ns3)
        m.update(beta=b, sweep="reset_capacity")
        mrows.append(m)
    # commitment sweep: programme 0 loses its reset (beta_1 -> 0) while the
    # other programmes remain under strong reset.
    for b1 in np.logspace(-2, 0.7, 120):
        m = multi_programme(alphas3, np.array([b1, 2.0, 2.0]), ns3)
        m.update(beta=b1, sweep="commitment")
        mrows.append(m)
    multi = pd.DataFrame(mrows)
    multi.to_csv(os.path.join(L.RESULTS, "model_multi.tsv"), sep="\t", index=False)

    # ---------- summary numbers ----------
    rates = pd.read_csv(os.path.join(L.RESULTS, "turnover_rates.csv.gz"))
    k_obs = rates.k_per_h.median()
    m = L.record_model(k_obs, k_obs, N=N)
    kb = L.KT_LN2
    atp = L.atp_energy_j()
    summary = pd.DataFrame([
        {"quantity": "median_observed_k_per_h", "value": k_obs, "unit": "h^-1",
         "note": "actinomycin-D fits, GSE269272"},
        {"quantity": "median_observed_half_life_h", "value": np.log(2) / k_obs,
         "unit": "h", "note": ""},
        {"quantity": "kB_T_ln2", "value": kb, "unit": "J/bit", "note": "310.15 K"},
        {"quantity": "ATP_free_energy", "value": atp, "unit": "J/ATP",
         "note": "50 kJ/mol physiological estimate"},
        {"quantity": "bits_per_ATP_at_floor", "value": atp / kb, "unit": "bits/ATP",
         "note": "maximum at the Landauer floor"},
        {"quantity": "median_transcript_length", "value": 3282, "unit": "nt",
         "note": "UCSC refGene hg38 median exon length"},
        {"quantity": "atp_per_median_transcript", "value": 3282 * 4, "unit": "ATP",
         "note": "4 ATP-equivalents per nt"},
        {"quantity": "transcript_energy", "value": 3282 * 4 * atp, "unit": "J",
         "note": "biochemical estimate"},
        {"quantity": "biochemical_over_floor_per_transcript",
         "value": 3282 * 4 * atp / kb, "unit": "dimensionless",
         "note": "one bit per erased transcript"},
        {"quantity": "p1_at_balanced", "value": m["p1"], "unit": "",
         "note": "alpha=beta"},
        {"quantity": "R_per_h_N1000_balanced", "value": m["R"], "unit": "h^-1",
         "note": ""},
        {"quantity": "landauer_W_N1000_balanced",
         "value": L.landauer_power(m["R"] / 3600), "unit": "W",
         "note": "1 bit per reset, per cell"},
        {"quantity": "atp_W_N1000_balanced", "value": m["R"] / 3600 * atp,
         "unit": "W", "note": "1 ATP per reset"},
    ])
    summary.to_csv(os.path.join(L.RESULTS, "model_summary.tsv"), sep="\t", index=False)
    print(summary.to_string(index=False))
    print("\nmulti-programme extremes:")
    print(multi.iloc[[0, 40, 80, -1]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
