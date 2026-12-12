"""Final analyses from processed public inputs. Exploratory files are read-only."""
from pathlib import Path
import importlib
import json
import re

import numpy as np
import pandas as pd
from scipy.constants import Boltzmann, Avogadro
from scipy.stats import spearmanr

import itp_lib as lib

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "cache"
DATA = ROOT / "reports/figure_data"
STATES = ("hPSC", "Ectoderm", "Mesoderm", "Endoderm")
RESULTS = []


def save(frame, name, index=False):
    frame.to_csv(DATA / name, sep="\t", index=index, float_format="%.10g")


def result(source, name, value, unit, file, meaning):
    RESULTS.append((source, name, value, unit, "scripts/final_analysis.py",
                    f"reports/figure_data/{file}", meaning))


def landscape():
    legacy = DATA / "_landscape_work"
    legacy.mkdir(exist_ok=True)
    module = importlib.import_module("01_landscape")
    original = lib.RESULTS
    try:
        lib.RESULTS = str(legacy)
        module.main()
    finally:
        lib.RESULTS = original
    sc = pd.read_csv(legacy / "landscape_sc_cells.csv.gz", index_col=0)
    bulk = pd.read_csv(legacy / "landscape_bulk.csv", index_col=0)
    panels = []
    for assay, frame in [("Single cell", sc), ("Bulk", bulk)]:
        programmes = list(json.loads((ROOT / "configs/programmes.json").read_text())["human"])
        cols = [f"p_{name}" for name in programmes]
        scores = frame[[f"score_{name}" for name in programmes]]
        for method, weights in [
            ("Original", frame[cols].set_axis(programmes, axis=1)),
            ("Unrectified", lib.lineage_distribution(scores.set_axis(programmes, axis=1), relu=False)),
        ]:
            first = frame.time_h.min()
            reference = weights[frame.time_h == first].mean()
            out = weights.assign(time_h=frame.time_h, assay=assay, method=method)
            out["divergence"] = (weights * np.log2(weights / reference)).sum(axis=1)
            # Restricted to the three embryonic germ layers.
            germ = weights[["Endoderm", "Mesoderm", "Ectoderm"]]
            germ = germ.div(germ.sum(axis=1), axis=0)
            out["endoderm_margin"] = germ.Endoderm - germ[["Mesoderm", "Ectoderm"]].max(axis=1)
            panels.append(out)
    full = pd.concat(panels)
    save(full, "information.tsv", index=True)
    save(sc[["S_R", "n_genes", "time_h"]], "network.tsv")
    for intermediate in legacy.glob("landscape_*"):
        intermediate.unlink()
    legacy.rmdir()
    rho = spearmanr(sc.S_R, sc.n_genes).statistic
    result("GSE75748", "Network entropy vs detected genes", rho, "Spearman rho",
           "network.tsv", "Cell-level descriptive association")
    for assay, group in full[full.method == "Original"].groupby("assay"):
        result("GSE75748", f"{assay} profiles", len(group), "profiles", "information.tsv", assay)
        for time, sub in group.groupby("time_h"):
            for col in ["Pluripotency", "Endoderm", "divergence", "endoderm_margin"]:
                result("GSE75748", f"{assay} {time:g} h {col}", sub[col].median(),
                       "bit" if col == "divergence" else "score weight", "information.tsv",
                       "Time-point median; within-assay scaling")


def read_human(kind):
    table = pd.read_csv(CACHE / "GSE269272" /
                        f"GSE269272_half_life_combined_assembly_0_1_8.{kind}.tsv.gz", sep="\t")
    columns = table.columns[5:]
    prefixes = dict(zip(STATES, ("H1", "Ect", "Mes", "end")))
    blocks = {}
    for state, prefix in prefixes.items():
        blocks[state] = {h: [c for c in columns if re.match(fr"{prefix}_{h}h", c)]
                         for h in (0, 1, 8)}
    return table, blocks


def human():
    tpm, columns = read_human("tpm")
    counts, _ = read_human("count")
    assert set(tpm.Transcript_ID) <= set(counts.Transcript_ID)
    qc = pd.DataFrame({"sample": tpm.columns[5:],
                       "tpm_sum": tpm.iloc[:, 5:].sum().values,
                       "assigned_reads": counts.iloc[:, 5:].sum().values})
    save(qc, "human_libraries.tsv")
    counts = counts.set_index("Transcript_ID").loc[tpm.Transcript_ID].reset_index()
    go = lib.load_gmt(str(CACHE / "genesets/go_bp_2023.gmt"))
    classes = {
        "Pol II regulation": "Regulation Of Transcription By RNA Polymerase II (GO:0006357)",
        "Chromatin organisation": "Chromatin Organization (GO:0006325)",
        "Chromatin remodelling": "Chromatin Remodeling (GO:0006338)",
        "Endoderm": "Endoderm Development (GO:0007492)",
        "Mesoderm": "Mesoderm Development (GO:0007498)",
        "Ectoderm": "Ectoderm Development (GO:0007398)",
    }
    ids = tpm.ENSG_ID.notna() & tpm.GNAME.notna()
    symbols = tpm.loc[ids].groupby("ENSG_ID").GNAME.agg("first").str.upper()
    gene_tables = {kind: table[ids].groupby("ENSG_ID")[list(table.columns[5:])].sum()
                   for kind, table in [("tpm", tpm), ("count", counts)]}
    effects, spreads, genes = [], [], []
    rng = np.random.default_rng(581)
    for kind, values in gene_tables.items():
        for cutoff in ([0.5, 1, 2] if kind == "tpm" else [10]):
            common = values.min(axis=1) >= cutoff
            positive = values.loc[common]
            state_values = {}
            for state, times in columns.items():
                # Geometric sample means preserve additive log normalisers.
                log_expr = pd.DataFrame({time: np.log(positive[cols]).mean(axis=1)
                                         for time, cols in times.items()})
                for start, end in [(0, 8), (0, 1), (1, 8)]:
                    decline = (log_expr[start] - log_expr[end]) / (end - start)
                    centred = decline - decline.median()
                    state_values[state, start, end] = centred
                    bins = pd.qcut(log_expr[0].rank(method="first"), 10, labels=False)
                    iqr = centred.quantile(.75) - centred.quantile(.25)
                    spreads.append((kind, cutoff, state, start, end, len(centred), iqr))
                    if kind == "tpm" and cutoff == 1 and (start, end) == (0, 8):
                        genes.append(pd.DataFrame({"state": state, "gene": symbols[centred.index],
                                                   "relative_decline": centred}))
                    for label, term in classes.items():
                        members = symbols[centred.index].isin({g.upper() for g in go[term]})
                        if members.sum() < 3:
                            continue
                        null_sets = []
                        for _, ix in bins.groupby(bins).groups.items():
                            n = int(members.loc[ix].sum())
                            pool = centred.loc[ix[~members.loc[ix]]].to_numpy()
                            if n:
                                null_sets.append(rng.choice(pool, (999, n), replace=True))
                        null = np.median(np.concatenate(null_sets, axis=1), axis=1)
                        focal = centred[members].median()
                        effects.append((kind, cutoff, state, start, end, label, members.sum(),
                                        focal - np.median(null), np.quantile(null,.025) - np.median(null),
                                        np.quantile(null,.975) - np.median(null),
                                        (1 + (null >= focal).sum()) / (1 + len(null))))
            if kind == "tpm" and cutoff == 1:
                for state in STATES[1:]:
                    a, b = state_values["hPSC", 0, 8], state_values[state, 0, 8]
                    rho = spearmanr(a, b).statistic
                    result("GSE269272", f"Relative ranking hPSC vs {state}", rho, "Spearman rho",
                           "human_genes.tsv.gz", "Same gene set across states")
    names = ["input", "cutoff", "state", "start_h", "end_h"]
    spread = pd.DataFrame(spreads, columns=names + ["n_genes", "iqr"])
    effect = pd.DataFrame(effects, columns=names + ["class", "n_genes", "excess", "null_lo", "null_hi", "p_upper"])
    save(spread, "human_spread.tsv")
    save(effect, "human_classes.tsv")
    save(pd.concat(genes), "human_genes.tsv.gz", index=True)
    for row in spread.query("input == 'tpm' and cutoff == 1 and start_h == 0 and end_h == 8").itertuples():
        result("GSE269272", f"{row.state} relative-decline IQR", row.iqr, "h^-1",
               "human_spread.tsv", "Shift-invariant dispersion")
    for _, row in effect.query("input == 'tpm' and cutoff == 1 and start_h == 0 and end_h == 8").iterrows():
        result("GSE269272", f"{row.state} {row['class']} excess", row.excess, "h^-1",
               "human_classes.tsv", f"Expression-matched contrast among {row.n_genes} class genes")
    result("GSE269272", "Primary matched genes", len(genes[0]), "genes", "human_genes.tsv.gz",
           "All libraries at least 1 TPM")


def nmd():
    frame = importlib.import_module("03_nmd").load()
    retained, abundance = {}, {}
    for genotype in ("WT", "Smg5", "Smg6"):
        reads = {t: frame[[f"{genotype}_{t}_{rep}_read" for rep in (1,2)]].sum(axis=1)
                 for t in ("t0", "4SU", "3h", "6h")}
        fraction = {t: frame[[f"{genotype}_{t}_{rep}_tc" for rep in (1,2)]].sum(axis=1)
                    / reads[t].replace(0, np.nan) for t in reads}
        baseline = fraction["4SU"] - fraction["t0"]
        ref = frame[[f"{genotype}_t0_{rep}_read" for rep in (1,2)]]
        abundance[genotype] = (ref / ref.sum(axis=0)).mean(axis=1) * 1e6
        for chase in ("3h", "6h"):
            eligible = (reads[chase] >= 400) & (reads["4SU"] >= 400) & (reads["t0"] >= 200) & (baseline >= .02)
            retained[genotype, chase] = ((fraction[chase] - fraction["t0"]) / baseline).where(eligible)
    paired = []
    for chase in ("3h", "6h"):
        for ko in ("Smg5", "Smg6"):
            sub = pd.concat([retained["WT", chase], retained[ko, chase]], axis=1,
                            keys=["WT", "KO"]).dropna()
            sub = sub.assign(chase=chase, genotype=ko, difference=sub.KO - sub.WT)
            paired.append(sub)
            result("GSE153455", f"{ko} at {chase} median paired retention gain", sub.difference.median(),
                   "fraction", "nmd_retention.tsv.gz", f"Matched across {len(sub)} genes")
            result("GSE153455", f"{ko} at {chase} matched label-retention genes", len(sub),
                   "genes", "nmd_retention.tsv.gz", "Matched coverage")
    save(pd.concat(paired), "nmd_retention.tsv.gz", index=True)
    go = lib.load_gmt(str(CACHE / "genesets/go_bp_2023.gmt"))
    terms = {"Stem-cell development": "Stem Cell Development (GO:0048864)",
             "Endoderm": "Endoderm Development (GO:0007492)",
             "Mesoderm": "Mesoderm Development (GO:0007498)",
             "Ectoderm": "Ectoderm Development (GO:0007398)",
             "Trophectoderm proxy": "Placenta Development (GO:0001890)"}
    rows = []
    for name, term in terms.items():
        row = {"programme": name}
        for ko in ("Smg5", "Smg6"):
            wt, alt = abundance["WT"], abundance[ko]
            include = ((wt > 1) | (alt > 1)) & wt.index.isin([g.upper() for g in go[term]])
            row[f"{ko}_n"] = include.sum()
            row[f"{ko}_median_log2FC"] = np.log2((alt[include] + 1)/(wt[include] + 1)).median()
        rows.append(row)
    programmes = pd.DataFrame(rows)
    save(programmes, "nmd_programmes.tsv")
    for row in programmes.itertuples():
        result("GSE153455", f"Smg6 {row.programme}", row.Smg6_median_log2FC, "log2 fold change",
               "nmd_programmes.tsv", f"Relative steady-state abundance, {row.Smg6_n} genes")


def theory_energy():
    beta = np.geomspace(.01, 100, 240)
    alpha = .15
    p = alpha / (alpha + beta)
    curves = pd.DataFrame({"beta": beta, "occupancy": p, "relative_flux": beta * p / alpha,
                           "survival_1h": np.exp(-beta), "survival_4h": np.exp(-beta*4),
                           "survival_8h": np.exp(-beta*8), "cost_per_record_over_epsilon": beta})
    assert np.allclose(curves.occupancy + curves.relative_flux, 1)
    save(curves, "theory.tsv")
    time = np.linspace(0, 8, 80)
    a = np.exp(-.16*time)
    other = np.exp(-.05*time)
    factor = np.exp(-.15*time)
    apparent = 2*a/(a + other)
    assert np.allclose(apparent, 2*a*factor/(a*factor + other*factor))
    save(pd.DataFrame({"time_h": time, "apparent": apparent,
                       "absolute_a": a, "absolute_b": a*factor}), "offset_demo.tsv")
    alpha = np.array([.30, .15, .05])
    n = np.array([300, 300, 400])
    sweeps = []
    for label, b in [("Shared reset", np.broadcast_to(beta[:, None], (len(beta),3))),
                     ("Selective persistence", np.column_stack((beta, np.full((len(beta),2), 2))))]:
        m = n * alpha / (alpha + b)
        q = m / m.sum(axis=1, keepdims=True)
        sweeps.append(pd.DataFrame({"scenario": label, "beta": beta, "R": (m*b).sum(axis=1),
                                    "specificity": np.log2(3) + (q*np.log2(q)).sum(axis=1)}))
    model = pd.concat(sweeps, ignore_index=True)
    save(model, "programmes_model.tsv")
    for scenario, frame in model.groupby("scenario"):
        for row in frame.iloc[[0, -1]].itertuples():
            result("Model", f"{scenario} at {row.beta:g} h^-1 reset flux", row.R,
                   "events/h", "programmes_model.tsv", "Illustrative three-programme model")
            result("Model", f"{scenario} at {row.beta:g} h^-1 specificity", row.specificity,
                   "bits", "programmes_model.tsv", "KL divergence from uniform")
    rates = np.array([.01, 2, 100])
    b = np.column_stack((rates, np.full((len(rates), 2), 2)))
    occupied = n * alpha / (alpha + b)
    q = occupied / occupied.sum(axis=1, keepdims=True)
    points = pd.DataFrame({"beta_selected": rates, "flux": np.sum(occupied*b, axis=1),
                           "specificity": np.log2(3) + np.sum(q*np.log2(q), axis=1)})
    save(points, "programme_commitment_points.tsv")
    for row in points.itertuples():
        result("Model", f"Selective persistence at {row.beta_selected:g} h^-1", row.flux,
               "events/h", "programme_commitment_points.tsv", "Other reset rates fixed at 2 h^-1")
    floor = Boltzmann * 310.15 * np.log(2)
    atp = 50_000 / Avogadro
    length, cost, pool = 3282, 4, 200_000
    k = np.geomspace(.025,.5,160)
    turnover = pool * k
    energy = pd.DataFrame({"k_per_h": k, "turnover_per_cell_h": turnover,
                           "ATPeq_per_cell_h": turnover * length * cost,
                           "conditional_floor_J_per_cell_h": turnover * floor})
    for density in [100, 200, 400]:
        energy[f"scenario_pmol_per_min_10ug_at_{density}pg"] = (
            energy.ATPeq_per_cell_h * 1e12 / Avogadro / 60 * (1e7 / density))
    save(energy, "energy_scenarios.tsv")
    sensitivity = []
    for concentration in (100_000, 200_000, 400_000):
        for nucleotide_cost in (2, 4, 5):
            for renewal_rate in (.05, .10, .20):
                flux = concentration * renewal_rate
                sensitivity.append((concentration, nucleotide_cost, renewal_rate, flux,
                                    flux * length * nucleotide_cost, flux * floor))
    save(pd.DataFrame(sensitivity, columns=["pool", "ATPeq_per_nt", "k_per_h",
                                           "molecules_per_cell_h", "ATPeq_per_cell_h",
                                           "ideal_1bit_J_per_cell_h"]), "energy_sensitivity.tsv")
    for name, value in [("Minimum plotted commitment duration", 1),
                        ("Intermediate plotted commitment duration", 4),
                        ("Maximum plotted commitment duration", 8)]:
        result("Model", name, value, "h", "theory.tsv", "Illustrative threshold window")
    scale = pd.DataFrame({"quantity": ["Ideal reset (1 bit)", "ATP hydrolysis", "RNA replacement"],
                          "J_per_event": [floor, atp, length * cost * atp]})
    save(scale, "event_energy.tsv")
    save(pd.DataFrame({"events_per_cell_h": [28296], "J_per_cell_h": [28296*floor]}),
         "legacy_energy_audit.tsv")
    assert np.isclose(floor, 2.96811367e-21, rtol=1e-8, atol=0)
    assert np.isclose(atp, 8.30269534e-20, rtol=1e-8, atol=0)
    assert np.isclose(floor / (length * cost * atp), 2.723e-6, rtol=.001, atol=0)
    assert np.isclose(Avogadro * 1e-12 * 60 * 200 / 1e7, 7.226568912e8)
    # Audit the historical illustrative flux without reusing it as a measurement.
    old_flux = 28296
    assert np.isclose(old_flux * floor, 8.3985744e-17, rtol=1e-7, atol=0)
    result("Historical arithmetic", "One-bit floor for 28296 events per hour", old_flux*floor,
           "J/cell/h", "legacy_energy_audit.tsv", "Legacy scenario outside the final inference")
    for row in scale.itertuples():
        result("Model", row.quantity, row.J_per_event, "J/event", "event_energy.tsv",
               "Conditional floor or assumed biochemical scale")
    for name, value, unit in [("Figure 1 writing rate", .15, "h^-1"),
                               ("Temperature", 310.15, "K"),
                               ("ATP free-energy magnitude", 50, "kJ/mol"),
                               ("RNA pool", pool, "molecules/cell"),
                               ("Representative RNA length", length, "nt"),
                               ("Biochemical scenario cost per nucleotide", cost, "ATP-equivalent/nt"),
                               ("ATP energy over bit floor", atp/floor, "bits/ATP"),
                               ("Bit floor over biochemical energy", floor/(length*cost*atp), "ratio"),
                               ("Replacement at k=0.1", pool*.1*length*cost, "ATP-equivalent/cell/h"),
                               ("Replacement at k=0.1 and 200 pg", pool*.1*length*cost/7.226568912e8,
                                "pmol/min/10 ug")]:
        result("Model", name, value, unit, "energy_scenarios.tsv", "Illustrative scale")


def labelled_rna(inputs):
    raw = pd.read_csv(inputs / "steinbrecht_kinetics.tsv.gz", sep="\t")
    summaries, profiles = [], []
    for weight in ("t0_tpm", "whole_tpm"):
        for rate, name in [("direct_per_min", "Direct whole cell"),
                           ("model_per_min", "Compartment-derived")]:
            use = raw.loc[(raw[weight] > 0) & (raw[rate] > 0), ["gene_id", weight, rate]]
            k = use[rate] * 60
            w = use[weight]
            mean = np.average(k, weights=w)
            summaries.append((weight, name, len(use), w.sum()/raw[weight].sum(), mean,
                              np.log(2)/k.median(), 1/mean, mean*200_000*3282*4))
            profiles.append(pd.DataFrame({"weight": weight, "fit": name, "gene_id": use.gene_id,
                                          "rate_per_h": k, "weight_fraction": w/w.sum()}))
    units = ["weight", "fit", "n", "fraction_supplied_weight", "weighted_rate",
             "median_half_life_h", "stock_to_flux_h", "scenario_atp_per_cell_h"]
    summary = pd.DataFrame(summaries, columns=units)
    save(summary, "steinbrecht_summary.tsv")
    save(pd.concat(profiles), "steinbrecht_panel.tsv.gz")
    for row in summary.itertuples():
        for name, unit in zip(units[2:], ["genes", "fraction", "h^-1", "h", "h", "ATP-equivalent/cell/h"]):
            result("GSE252199", f"{row.fit} {row.weight} {name}", getattr(row, name), unit,
                   "steinbrecht_summary.tsv", "Independent mouse ESC data; represented RNA pool")


def labelled_protein(inputs):
    raw = pd.read_csv(inputs / "alamillo_proteins.tsv.gz", sep="\t")
    paired = raw.dropna(subset=["self_rate", "exit_rate"]).copy()
    paired["delta_per_h"] = paired.exit_rate - paired.self_rate
    save(paired[["uniprot", "self_rate", "self_r2", "exit_rate", "exit_r2", "delta_per_h"]],
         "protein_paired.tsv.gz")
    for label, frame in [("All paired fits", paired),
                         ("Paired protein-level R2 at least 0.7",
                          paired.query("self_r2 >= .7 and exit_r2 >= .7"))]:
        for quantity, value, unit in [
            ("matched proteins", len(frame), "proteins"),
            ("median paired change", frame.delta_per_h.median(), "h^-1"),
            ("fraction with higher exit rate", (frame.delta_per_h > 0).mean(), "fraction"),
        ]:
            result("Alamillo et al. 2025", f"{label} {quantity}", value, unit,
                   "protein_paired.tsv.gz", "Apparent isotope incorporation, not pure degradation")
    baseline = raw.dropna(subset=["self_rate", "copies_per_cell", "length_aa", "mass_da"])
    mass = np.dot(baseline.copies_per_cell, baseline.mass_da) / Avogadro * 1e12
    rows = []
    for doubling in (24, 30, 36):
        growth = np.log(2)/doubling
        residual = np.maximum(baseline.self_rate - growth, 0)
        translation = 4 * np.dot(residual, baseline.copies_per_cell * baseline.length_aa)
        rows.append((doubling, growth, len(baseline), mass, translation,
                     int((baseline.self_rate <= growth).sum())))
        result("Alamillo et al. 2025 + model", f"Protein elongation scenario at {doubling} h doubling",
               translation, "ATP-equivalent/cell/h", "protein_scenarios.tsv",
               "Represented hiPSC proteins; positive excess above growth")
    save(pd.DataFrame(rows, columns=["doubling_h", "growth_per_h", "n_proteins", "represented_mass_pg",
                                     "elongation_ATPeq_per_cell_h", "n_below_growth"]),
         "protein_scenarios.tsv")
    result("Alamillo et al. 2025 + model", "Represented baseline protein mass", mass,
           "pg/cell", "protein_scenarios.tsv", "Proteomic ruler estimates for the represented proteins")
    result("Alamillo et al. 2025 + model", "Proteins with baseline model inputs", len(baseline),
           "proteins", "protein_scenarios.tsv", "Table S4 baseline rate, copy number and length")


def independent():
    inputs = ROOT / "research/final_inputs"
    labelled_rna(inputs)
    labelled_protein(inputs)
    sharova = pd.read_csv(inputs / "sharova_s2.tsv.gz", sep="\t")
    conditions = ["LIF+", "LIF withdrawal", "Retinoic acid"]
    # Zero can denote a missing rate. Regression point counts distinguish it
    # from an estimated zero in a sampled condition.
    matched = sharova[(sharova[[c + " points" for c in conditions]] > 0).all(axis=1)]
    out = []
    for condition in conditions:
        diff = matched[condition] - matched["LIF+"]
        out.append((condition, len(matched), matched[condition].median(), diff.median()))
    summary = pd.DataFrame(out, columns=["condition", "n_genes", "median_rate", "paired_delta"])
    save(summary, "sharova.tsv")
    for row in summary.itertuples():
        result("GSE13609", f"{row.condition} median reference-anchored rate", row.median_rate,
               "h^-1", "sharova.tsv", f"{row.n_genes} matched probes represented by gene")
        result("GSE13609", f"{row.condition} paired median change from LIF+", row.paired_delta,
               "h^-1", "sharova.tsv", "Stable-gene normalisation; separate mouse model")
    birket = pd.read_csv(inputs / "birket_published.tsv", sep="\t")
    birket["oxphos"] = birket.coupled_ocr * 2 * birket.po
    birket["total"] = birket.oxphos / birket.oxidative_fraction
    birket["glycolysis"] = birket.total - birket.oxphos
    save(birket, "birket.tsv")
    for row in birket.itertuples():
        for name, unit in [("coupled_ocr", "pmol O2/min/10 ug protein"),
                           ("oxidative_fraction", "fraction"), ("po", "ATP/O atom")]:
            result("Birket et al. 2011", f"{row.state} {name}", getattr(row, name), unit,
                   "birket.tsv", "Published inputs to ATP-supply estimate")
        for name in ("oxphos", "glycolysis", "total"):
            result("Birket et al. 2011", f"{row.state} {name}", getattr(row, name),
                   "pmol ATP/min/10 ug protein", "birket.tsv", "Reconstructed from published OCR and rounded fractions")
    other = pd.read_csv(inputs / "published_context.tsv", sep="\t")
    save(other, "published_context.tsv")
    for row in other.itertuples():
        result(row.source, row.result, row.value, row.unit, "published_context.tsv", row.interpretation)


if __name__ == "__main__":
    landscape()
    human()
    nmd()
    theory_energy()
    independent()
    pd.DataFrame(RESULTS, columns=["source", "result", "value", "unit", "script",
                                  "output", "interpretation"]).to_csv(
        ROOT / "reports/final_results.tsv", sep="\t", index=False, float_format="%.10g")
