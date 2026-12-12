#!/usr/bin/env python3
"""Publication figures (Journal of Theoretical Biology format).

Figure 1  differentiation as information acquisition (GSE75748)
Figure 2  pluripotency as high transcript turnover (GSE269272)
Figure 3  RNA-surveillance perturbation (GSE153455)
Figure 4  record model, Landauer floor and biochemical cost (theory)
Figure S1 negative controls: network entropy and programme-pool turnover

All panels read results/ tables. Model panels are labelled as models.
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

plt = L.set_style()
from matplotlib import gridspec
from matplotlib.patches import FancyBboxPatch

STATE_COLORS = {"hPSC": "#2E5E8C", "mesoderm": "#C8553D",
                "endoderm": "#3F8A5B", "ectoderm": "#8C6BAE"}
STATE_LABEL = {"hPSC": "hPSC", "mesoderm": "Mesoderm", "endoderm": "Endoderm",
               "ectoderm": "Ectoderm"}
PROG_COLORS = {"Pluripotency": "#2E5E8C", "Endoderm": "#3F8A5B",
               "Mesoderm": "#C8553D", "Ectoderm": "#8C6BAE",
               "Trophectoderm": "#D9A441"}
GCOL = {"WT": "#777777", "Smg5": "#D9A441", "Smg6": "#8C6BAE"}
GREY = "#444444"


def save(fig, name):
    fig.savefig(os.path.join(L.FIGURES, f"{name}.pdf"), format="pdf")
    fig.savefig(os.path.join(L.FIGURES, f"{name}.png"), format="png", dpi=300)
    plt.close(fig)


def panel(ax, letter, title=None):
    ax.text(-0.18, 1.07, letter, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="top", ha="left")
    if title:
        ax.set_title(title, loc="left", pad=3)


def umap_timecourse():
    counts = L.read_expression_csv_gz(os.path.join(L.CACHE, "GSE75748",
                                                  "GSE75748_sc_time_course_ec.csv.gz")).clip(lower=0)
    times = np.array([int(re.search(r"(\d+)h", c).group(1)) for c in counts.columns])
    cpm = counts.div(counts.sum(0), axis=1) * 1e4
    logc = np.log1p(cpm)
    keep = logc.var(axis=1).sort_values(ascending=False).index[:2000]
    X = logc.loc[keep].T.values
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    from sklearn.decomposition import PCA
    import umap
    pcs = PCA(n_components=30, random_state=0).fit_transform(X)
    emb = umap.UMAP(n_neighbors=20, min_dist=0.3, random_state=0).fit_transform(pcs)
    return emb, times


# --------------------------------------------------------------------------
# Figure 1
# --------------------------------------------------------------------------
def fig1():
    cells = pd.read_csv(os.path.join(L.RESULTS, "landscape_sc_cells.csv.gz"), index_col=0)
    bulk = pd.read_csv(os.path.join(L.RESULTS, "landscape_bulk.csv"), index_col=0)
    bulk["time_h"] = [float(re.search(r"(\d+)h", i).group(1)) for i in bulk.index]
    bulk = bulk.sort_values("time_h")
    emb, times = umap_timecourse()

    fig = plt.figure(figsize=(7.2, 4.9))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.62, wspace=0.58)

    ax = fig.add_subplot(gs[0, 0])
    sca = ax.scatter(emb[:, 0], emb[:, 1], c=times, cmap="viridis", s=2, lw=0, alpha=0.85)
    cb = fig.colorbar(sca, ax=ax, fraction=0.046, pad=0.02, ticks=[0, 24, 48, 72, 96])
    cb.set_label("time (h)", fontsize=7); cb.ax.tick_params(labelsize=6)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
    panel(ax, "a", "hESC→endoderm (758 cells)")

    ax = fig.add_subplot(gs[0, 1])
    for name, col in [("p_Pluripotency", PROG_COLORS["Pluripotency"]),
                      ("p_Endoderm", PROG_COLORS["Endoderm"]),
                      ("p_Mesoderm", PROG_COLORS["Mesoderm"]),
                      ("p_Ectoderm", PROG_COLORS["Ectoderm"])]:
        med = cells.groupby("time_h")[name].median()
        q1 = cells.groupby("time_h")[name].quantile(.25)
        q3 = cells.groupby("time_h")[name].quantile(.75)
        ax.plot(med.index, med.values, color=col, marker="o", ms=2.5,
                label=name.replace("p_", ""))
        ax.fill_between(med.index, q1.values, q3.values, color=col, alpha=0.15, lw=0)
    ax.set_xlabel("time (h)"); ax.set_ylabel("programme probability")
    ax.legend(fontsize=5.5, ncol=2, loc="upper right", handlelength=1)
    panel(ax, "b", "Lineage programmes")

    ax = fig.add_subplot(gs[0, 2])
    med = cells.groupby("time_h").DKL_from_0h.median()
    q1 = cells.groupby("time_h").DKL_from_0h.quantile(.25)
    q3 = cells.groupby("time_h").DKL_from_0h.quantile(.75)
    ax.plot(med.index, med.values, color=GREY, marker="o", ms=2.5)
    ax.fill_between(med.index, q1.values, q3.values, color=GREY, alpha=0.15, lw=0)
    ax.set_xlabel("time (h)"); ax.set_ylabel("$D_{KL}$ from 0 h (bits)")
    panel(ax, "c", "Divergence from pluripotent reference")

    ax = fig.add_subplot(gs[1, 0])
    order = ["Pluripotency", "Endoderm", "Mesoderm", "Ectoderm", "Trophectoderm"]
    mean_p = cells.groupby("time_h")[[f"p_{o}" for o in order]].mean()
    ax.stackplot(mean_p.index, [mean_p[f"p_{o}"].values for o in order],
                 colors=[PROG_COLORS[o] for o in order], labels=order, lw=0)
    ax.set_xlim(mean_p.index.min(), mean_p.index.max()); ax.set_ylim(0, 1)
    ax.set_xlabel("time (h)"); ax.set_ylabel("mean programme fraction")
    ax.legend(fontsize=5.2, loc="lower left", ncol=2, handlelength=1)
    panel(ax, "d", "Programme composition")

    ax = fig.add_subplot(gs[1, 1])
    ax.plot(bulk.time_h, bulk.p_Pluripotency, color=PROG_COLORS["Pluripotency"],
            marker="o", ms=2.5, label="Pluripotency")
    ax.plot(bulk.time_h, bulk.p_Endoderm, color=PROG_COLORS["Endoderm"],
            marker="o", ms=2.5, label="Endoderm")
    ax.plot(bulk.time_h, bulk.DKL_from_mean / 2, color=GREY, marker="s", ms=2,
            ls="--", label="$D_{KL}$/2")
    ax.set_xlabel("time (h)"); ax.set_ylabel("probability / bits")
    ax.legend(fontsize=5.5, handlelength=1)
    panel(ax, "e", "Bulk RNA-seq validation")

    ax = fig.add_subplot(gs[1, 2])
    metrics = {"$D_{KL}$": cells.DKL_from_0h, "$I_{lin}$": cells.I_lineage,
               "$S_R$": cells.S_R, "$S_R$ z": cells.S_R_z}
    rhos = [stats.spearmanr(cells.time_h, v)[0] for v in metrics.values()]
    cols = ["#2E5E8C" if r > 0 else "#C8553D" for r in rhos]
    ax.barh(range(len(rhos)), rhos, color=cols, height=0.6)
    ax.set_yticks(range(len(rhos))); ax.set_yticklabels(list(metrics), fontsize=7)
    ax.axvline(0, color="black", lw=0.5)
    ax.set_xlabel("Spearman ρ with time")
    ax.set_xlim(-0.4, 1.0)
    panel(ax, "f", "Operationalisation comparison")
    save(fig, "fig1_landscape")


# --------------------------------------------------------------------------
# Figure 2
# --------------------------------------------------------------------------
def fig2():
    rates = pd.read_csv(os.path.join(L.RESULTS, "turnover_rates.csv.gz"))
    summ = pd.read_csv(os.path.join(L.RESULTS, "energetics_summary.tsv"), sep="\t")
    enr = pd.read_csv(os.path.join(L.RESULTS, "turnover_enrichment.tsv"), sep="\t")
    states = ["hPSC", "ectoderm", "mesoderm", "endoderm"]
    vals = summ.set_index("state").loc[states]

    fig = plt.figure(figsize=(7.2, 4.9))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.62, wspace=0.55)

    ax = fig.add_subplot(gs[0, 0])
    data = [np.log10(rates[rates.state == s].half_life.clip(0.1, 200)) for s in states]
    bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False,
                    medianprops=dict(color="black", lw=0.8),
                    whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    for patch, s in zip(bp["boxes"], states):
        patch.set_facecolor(STATE_COLORS[s]); patch.set_alpha(0.8); patch.set_lw(0.5)
    ax.set_xticks(range(1, 5)); ax.set_xticklabels([STATE_LABEL[s] for s in states], rotation=25)
    ax.set_ylabel("log$_{10}$ half-life (h)")
    panel(ax, "a", "mRNA half-life by state")

    ax = fig.add_subplot(gs[0, 1])
    med = [rates[rates.state == s].half_life.median() for s in states]
    ci = [L.bootstrap_ci(rates[rates.state == s].half_life.values) for s in states]
    ax.bar(range(4), med, color=[STATE_COLORS[s] for s in states], width=0.6)
    ax.errorbar(range(4), med, yerr=[[m - c[0] for m, c in zip(med, ci)],
                                    [c[1] - m for m, c in zip(med, ci)]],
                fmt="none", ecolor="black", lw=0.8, capsize=2)
    ax.set_xticks(range(4)); ax.set_xticklabels([STATE_LABEL[s] for s in states], rotation=25)
    ax.set_ylabel("median half-life (h)")
    panel(ax, "b", "Turnover fastest in hPSC")

    ax = fig.add_subplot(gs[0, 2])
    a = rates[rates.state == "hPSC"].set_index("gene").half_life
    b = rates[rates.state == "endoderm"].set_index("gene").half_life
    common = a.index.intersection(b.index)
    ax.scatter(a[common], b[common], s=1, lw=0, c=GREY, alpha=0.25)
    ax.plot([0.1, 100], [0.1, 100], color="#C8553D", lw=0.8, ls="--")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.1, 100); ax.set_ylim(0.1, 100)
    ax.set_xlabel("hPSC half-life (h)"); ax.set_ylabel("endoderm half-life (h)")
    ax.text(0.04, 0.96, f"n = {len(common):,}\nδ = {L.cliffs_delta(a[common], b[common]):.2f}",
            transform=ax.transAxes, va="top", fontsize=6.5)
    panel(ax, "c", "Identical transcripts")

    ax = fig.add_subplot(gs[1, 0])
    ax.bar(range(4), vals.atp_per_stored_tpm, color=[STATE_COLORS[s] for s in states], width=0.6)
    ax.set_xticks(range(4)); ax.set_xticklabels([STATE_LABEL[s] for s in states], rotation=25)
    ax.set_ylabel("ATP-equiv. per stored TPM")
    panel(ax, "d", "Turnover per stored expression")

    ax = fig.add_subplot(gs[1, 1])
    ax.bar(range(4), vals.effective_lifetime_h, color=[STATE_COLORS[s] for s in states], width=0.6)
    ax.set_xticks(range(4)); ax.set_xticklabels([STATE_LABEL[s] for s in states], rotation=25)
    ax.set_ylabel("effective lifetime (h)")
    panel(ax, "e", "1 / expression-weighted $k$")

    ax = fig.add_subplot(gs[1, 2])
    sub = enr[(enr.state == "hPSC") & (enr.q < 0.05)].sort_values("p").head(7)
    labels = [t.split(" (GO")[0] for t in sub.term][::-1]
    ax.barh(range(len(sub)), -np.log10(sub.q)[::-1], color="#2E5E8C", height=0.6)
    ax.set_yticks(range(len(sub))); ax.set_yticklabels(labels, fontsize=5.6)
    ax.set_xlabel("−log$_{10}$ q (fast-turnover enrichment)")
    panel(ax, "f", "What is erased fastest in hPSC")
    save(fig, "fig2_turnover")


# --------------------------------------------------------------------------
# Figure 3
# --------------------------------------------------------------------------
def fig3():
    hl = pd.read_csv(os.path.join(L.RESULTS, "nmd_half_lives.csv.gz"))
    se = pd.read_csv(os.path.join(L.RESULTS, "nmd_steady_state.csv.gz"))
    go = pd.read_csv(os.path.join(L.RESULTS, "nmd_go_programmes.tsv"), sep="\t")
    h3 = hl[hl.chase_h == 3]
    genotypes = ["WT", "Smg5", "Smg6"]

    fig = plt.figure(figsize=(7.2, 4.4))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.62, wspace=0.55)

    ax = fig.add_subplot(gs[0, 0])
    data = [np.log10(h3[h3.geno == g].half_life.clip(0.1, 100)) for g in genotypes]
    bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False,
                    medianprops=dict(color="black", lw=0.8),
                    whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    for patch, g in zip(bp["boxes"], genotypes):
        patch.set_facecolor(GCOL[g]); patch.set_alpha(0.85); patch.set_lw(0.5)
    ax.set_xticks(range(1, 4)); ax.set_xticklabels(["WT", "Smg5\nKO", "Smg6\nKO"])
    ax.set_ylabel("log$_{10}$ half-life (h)")
    panel(ax, "a", "NMD loss slows decay")

    ax = fig.add_subplot(gs[0, 1])
    a = h3[h3.geno == "WT"].set_index("gene").half_life
    b = h3[h3.geno == "Smg6"].set_index("gene").half_life
    common = a.index.intersection(b.index)
    ax.scatter(a[common], b[common], s=1, lw=0, c=GREY, alpha=0.3)
    ax.plot([0.1, 100], [0.1, 100], color="#C8553D", lw=0.8, ls="--")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("WT half-life (h)"); ax.set_ylabel("Smg6 KO half-life (h)")
    ax.text(0.04, 0.96, f"n = {len(common):,}\nδ = {L.cliffs_delta(a[common], b[common]):.2f}",
            transform=ax.transAxes, va="top", fontsize=6.5)
    panel(ax, "b", "Matched transcripts")

    ax = fig.add_subplot(gs[0, 2])
    sub = se[se.ko == "Smg6"]
    ax.hist(sub.log2FC.clip(-2, 2), bins=80, color=GCOL["Smg6"], alpha=0.85, lw=0)
    ax.axvline(0, color="black", lw=0.6)
    ax.set_xlabel("log$_2$ FC (Smg6 KO / WT)"); ax.set_ylabel("genes")
    panel(ax, "c", "Steady-state accumulation")

    ax = fig.add_subplot(gs[1, 0])
    y = np.arange(len(go))
    ax.barh(y - 0.18, go.Smg5_median_log2FC, height=0.35, color=GCOL["Smg5"], label="Smg5 KO")
    ax.barh(y + 0.18, go.Smg6_median_log2FC, height=0.35, color=GCOL["Smg6"], label="Smg6 KO")
    ax.set_yticks(y); ax.set_yticklabels([p.split("(")[0] for p in go.programme], fontsize=5.8)
    ax.axvline(0, color="black", lw=0.5)
    ax.set_xlabel("median log$_2$ FC vs WT"); ax.legend(fontsize=5.5)
    panel(ax, "d", "Programme accumulation")

    ax = fig.add_subplot(gs[1, 1])
    for i, row in go.iterrows():
        ax.plot([row.WT_median_half_life, row.Smg6_median_half_life], [i, i],
                color="#BBBBBB", lw=1)
        ax.scatter(row.WT_median_half_life, i, color=GCOL["WT"], s=14, zorder=3)
        ax.scatter(row.Smg6_median_half_life, i, color=GCOL["Smg6"], s=14, zorder=3)
    ax.set_yticks(range(len(go)))
    ax.set_yticklabels([p.split("(")[0] for p in go.programme], fontsize=5.8)
    ax.set_xlabel("median half-life (h)")
    panel(ax, "e", "Programme half-lives")

    ax = fig.add_subplot(gs[1, 2])
    frac = []
    for ko in ["Smg5", "Smg6"]:
        a = h3[h3.geno == "WT"].set_index("gene").half_life
        b = h3[h3.geno == ko].set_index("gene").half_life
        common = a.index.intersection(b.index)
        frac.append(((b[common] - a[common]) > 0).mean())
    ax.bar(range(2), frac, color=[GCOL["Smg5"], GCOL["Smg6"]], width=0.5)
    ax.set_xticks(range(2)); ax.set_xticklabels(["Smg5 KO", "Smg6 KO"])
    ax.set_ylabel("fraction stabilised"); ax.set_ylim(0, 1)
    panel(ax, "f", "Direction of change")
    save(fig, "fig3_nmd")


# --------------------------------------------------------------------------
# Figure 4
# --------------------------------------------------------------------------
def fig4():
    grid = pd.read_csv(os.path.join(L.RESULTS, "model_grid.tsv"), sep="\t")
    ms = pd.read_csv(os.path.join(L.RESULTS, "model_summary.tsv"), sep="\t").set_index("quantity")
    multi = pd.read_csv(os.path.join(L.RESULTS, "model_multi.tsv"), sep="\t")
    rates = pd.read_csv(os.path.join(L.RESULTS, "turnover_rates.csv.gz"))
    summ = pd.read_csv(os.path.join(L.RESULTS, "energetics_summary.tsv"), sep="\t")

    fig = plt.figure(figsize=(7.2, 4.9))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.62, wspace=0.6)

    ax = fig.add_subplot(gs[0, 0])
    alphas = np.logspace(-2, 1, 200)
    for b in [0.05, 0.14, 0.5, 2.0]:
        p1 = alphas / (alphas + b)
        ax.plot(alphas, p1, label=rf"$\beta$={b}")
    ax.set_xscale("log"); ax.set_xlabel(r"write rate $\alpha$ (h$^{-1}$)")
    ax.set_ylabel(r"$p_1$"); ax.legend(fontsize=5.5)
    panel(ax, "a", "Stored occupancy")

    ax = fig.add_subplot(gs[0, 1])
    for b in [0.05, 0.14, 0.5, 2.0]:
        R = 1000 * alphas * b / (alphas + b)
        p1 = alphas / (alphas + b)
        h = -p1 * np.log2(p1) - (1 - p1) * np.log2(1 - p1)
        ax.plot(alphas, R / (1000 * h + 1e-12), label=rf"$\beta$={b}")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$\alpha$ (h$^{-1}$)"); ax.set_ylabel("turnover per stored bit (h$^{-1}$)")
    ax.legend(fontsize=5.5)
    panel(ax, "b", "Turnover per bit")

    ax = fig.add_subplot(gs[0, 2])
    for sweep, col, lab in [("reset_capacity", "#2E5E8C", "reset capacity"),
                           ("commitment", "#C8553D", "lineage commitment")]:
        s = multi[multi.sweep == sweep]
        ax.plot(s.R, s.I_specificity, color=col, label=lab)
    ax.set_xlabel("reset flux $R$ (records h$^{-1}$)")
    ax.set_ylabel("stored specificity (bits)")
    ax.legend(fontsize=5.5)
    panel(ax, "c", "Multi-programme model")

    ax = fig.add_subplot(gs[1, 0])
    med = rates.half_life
    ax.hist(np.log10(med.clip(0.1, 100)), bins=80, color=GREY, alpha=0.85, lw=0)
    ax.axvline(np.log10(med.median()), color="#C8553D", lw=1)
    ax.set_xlabel("log$_{10}$ half-life (h)"); ax.set_ylabel("genes")
    ax.text(0.05, 0.95, f"median {med.median():.2f} h", transform=ax.transAxes,
            va="top", fontsize=7)
    panel(ax, "d", "Observed decay constants")

    ax = fig.add_subplot(gs[1, 1])
    labels = ["Landauer\nfloor\n(1 bit)", "one ATP", "mRNA synthesis\n(median)"]
    vals = [ms.loc["kB_T_ln2", "value"], ms.loc["ATP_free_energy", "value"],
            ms.loc["transcript_energy", "value"]]
    ax.bar(range(3), vals, color=["#2E5E8C", "#3F8A5B", "#C8553D"], width=0.6)
    ax.set_yscale("log"); ax.set_ylabel("energy per erased record (J)")
    ax.set_xticks(range(3)); ax.set_xticklabels(labels, fontsize=5.5)
    for i, v in enumerate(vals):
        ax.text(i, v * 2, f"{v:.1e}", ha="center", fontsize=5.5)
    panel(ax, "e", "Energy scales")

    ax = fig.add_subplot(gs[1, 2])
    states = ["hPSC", "ectoderm", "mesoderm", "endoderm"]
    v = summ.set_index("state").loc[states]
    ax.bar(range(4), v.total_atp_per_cell_h, color=[STATE_COLORS[s] for s in states],
           width=0.55, label="mRNA turnover")
    # digitised mitochondrial ATP production from published basal OCR (Varum 2011)
    try:
        ec = pd.read_csv(os.path.join(L.RESULTS, "energy_comparison.tsv"), sep="\t")
        ec = ec[(ec.protein_pg_per_cell == 200) & ec.basal_ocr.notna()]
        ax.scatter(np.arange(len(ec)) + 4.3, ec.atp_per_cell_h, marker="D", s=14,
                   color="#555555", zorder=3, label="mito. ATP (Seahorse)")
        for i, (_, r) in enumerate(ec.iterrows()):
            ax.annotate(r.category, (i + 4.3, r.atp_per_cell_h), rotation=45,
                        fontsize=4.5, ha="left", va="bottom")
    except Exception:
        pass
    ax.set_yscale("log")
    ax.set_xticks(range(4)); ax.set_xticklabels([STATE_LABEL[s] for s in states], rotation=25)
    ax.set_ylabel("ATP-equiv. per cell per h")
    ax.legend(fontsize=5, loc="lower left")
    panel(ax, "f", "Turnover vs measured OCR")
    save(fig, "fig4_model")


# --------------------------------------------------------------------------
# Figure S1
# --------------------------------------------------------------------------
def figs1():
    cells = pd.read_csv(os.path.join(L.RESULTS, "landscape_sc_cells.csv.gz"), index_col=0)
    var = pd.read_csv(os.path.join(L.RESULTS, "landscape_celltype_variants.csv"))
    pools = pd.read_csv(os.path.join(L.RESULTS, "turnover_pool_fits.tsv"), sep="\t")

    fig = plt.figure(figsize=(7.2, 2.6))
    gs = gridspec.GridSpec(1, 3, figure=fig, wspace=0.55)

    ax = fig.add_subplot(gs[0, 0])
    ax.scatter(cells.n_genes, cells.S_R, s=2, lw=0, c=GREY, alpha=0.5)
    rho, pv = stats.spearmanr(cells.n_genes, cells.S_R)
    ax.set_xlabel("detected genes per cell"); ax.set_ylabel("$S_R$ (bits/step)")
    ax.text(0.03, 0.95, f"ρ = {rho:.2f}\np = {pv:.1e}", transform=ax.transAxes,
            va="top", fontsize=6.5)
    panel(ax, "a", "$S_R$ depth confound")

    ax = fig.add_subplot(gs[0, 1])
    order = ["H1", "H9", "DEC", "EC", "TB", "NPC", "HFF"]
    sub = var[(var.variant == "log1p") & var.type.isin(order)]
    data = [sub[sub.type == t].S_z.values for t in order]
    bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False,
                    medianprops=dict(color="black", lw=0.8),
                    whiskerprops=dict(lw=0.5), capprops=dict(lw=0.5))
    for patch in bp["boxes"]:
        patch.set_facecolor("#BBBBBB"); patch.set_alpha(0.8); patch.set_lw(0.4)
    ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels(order, rotation=45)
    ax.axhline(0, color="#999999", lw=0.5, ls=":")
    ax.set_ylabel("$S_R$ z-score (log1p)")
    panel(ax, "b", "Cell-type snapshot")

    ax = fig.add_subplot(gs[0, 2])
    for st, col in STATE_COLORS.items():
        s = pools[pools.state == st].dropna(subset=["pool_half_life"])
        ax.scatter(s.pool_t0_tpm.clip(lower=0.5), s.pool_half_life, color=col, s=14,
                   label=STATE_LABEL[st])
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("programme pool expression (TPM)"); ax.set_ylabel("pool half-life (h)")
    ax.legend(fontsize=5.5)
    panel(ax, "c", "Programme pools are sparse")
    save(fig, "figS1_controls")


if __name__ == "__main__":
    fig1(); print("fig1")
    fig2(); print("fig2")
    fig3(); print("fig3")
    fig4(); print("fig4")
    figs1(); print("figS1")
