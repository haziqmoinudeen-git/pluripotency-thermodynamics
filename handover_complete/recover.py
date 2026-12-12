"""Recover missing numerical views, output only under handover_complete."""
from pathlib import Path
import sys
import importlib
import shutil
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

H = Path(__file__).resolve().parent
ROOT = H.parent
sys.path.insert(0, str(ROOT / "scripts"))
import itp_lib as L
import final_analysis as F
O = H / "figure_data/recovered"
O.mkdir(parents=True, exist_ok=True)


def read(file):
    return pd.read_csv(ROOT / file, sep="," if ".csv" in file else "\t", keep_default_na=True)


def save(frame, file):
    frame.to_csv(O / (file + ".tsv"), sep="\t", index=False)


def stats_rows(frame, groups, columns):
    rows = []
    for name, group in frame.groupby(groups, dropna=False):
        key = dict(zip(groups, name if isinstance(name, tuple) else (name,)))
        for col in columns:
            x = group[col].dropna()
            if len(x):
                rows.append(dict(**key, quantity=col, n=len(x), mean=x.mean(), median=x.median(),
                                 q25=x.quantile(.25), q75=x.quantile(.75), sd=x.std()))
    return pd.DataFrame(rows)


def expression():
    sc = read("results/landscape_sc_cells.csv.gz")
    bulk = read("results/landscape_bulk.csv")
    names = ["S_R", "I_lineage", "H_lineage", "effective_K"] + [
        c for c in sc if c.startswith(("p_", "score_"))]
    for name, d, divergence in [("single_cell", sc, "DKL_from_0h"),
                                ("bulk", bulk, "DKL_from_mean")]:
        save(stats_rows(d, ["time_h"], names+[divergence]+(["S_R_z"] if name=="single_cell" else [])), name)
    profiles = read("reports/figure_data/information.tsv")
    labels = list(profiles.columns[1:6])
    profiles["entropy_bits"] = -(profiles[labels]*np.log2(profiles[labels])).sum(axis=1)
    profiles["specificity_bits"] = np.log2(5)-profiles.entropy_bits
    save(stats_rows(profiles, ["assay","method","time_h"], labels+
                    ["entropy_bits","specificity_bits","divergence","endoderm_margin"]), "information_summary")
    rows = []
    for name,d in [("single cells",sc),("single-cell time medians",sc.groupby("time_h").median(numeric_only=True).reset_index()),
                   ("bulk profiles",bulk),("bulk time medians",bulk.groupby("time_h").median(numeric_only=True).reset_index())]:
        for target in ["time_h","n_genes","lib_size"]:
            if target not in d:
                continue
            for var in names + ["S_R_z","DKL_from_0h","DKL_from_mean"]:
                if var in d:
                    rho,p = spearmanr(d[target],d[var],nan_policy="omit")
                    rows.append((name,len(d),target,var,rho,p))
    save(pd.DataFrame(rows,columns=["unit_of_analysis","n","predictor","quantity","rho","p"]), "expression_correlations")
    variants=read("results/landscape_celltype_variants.csv")
    save(stats_rows(variants,["variant","type"],["S","S_z","null_mean","null_sd","ngenes"]), "network_cell_types")
    net=L.load_omnipath(str(ROOT/"cache/omnipath_interactions.tsv"))
    save(pd.DataFrame([{"network_nodes":len(net.genes),"undirected_edges":net.A.nnz//2,
                        "adjacency_nonzero_entries":net.A.nnz}]),"network_size")
    figure=importlib.import_module("06_figures")
    emb, times = figure.umap_timecourse()
    save(pd.DataFrame({"cell":sc.iloc[:,0],"time_h":times,"UMAP1":emb[:,0],"UMAP2":emb[:,1]}),"legacy_umap")
    metrics=["S_R","S_R_z","I_lineage","DKL_from_0h"]
    # Export exact inputs for the legacy panel from archived per-cell observations.
    save(sc[["time_h",*metrics]],"legacy_entropy_panel")


def kinetics():
    human = read("results/turnover_rates.csv.gz")
    nmd = read("results/nmd_half_lives.csv.gz")
    se = read("results/nmd_steady_state.csv.gz")
    save(stats_rows(human,["state"],["half_life","k_per_h","t0_tpm","r2","synthesis_tpm_per_h"]),"legacy_human_summary")
    save(stats_rows(nmd,["geno","chase_h"],["half_life","k_per_h"]),"legacy_nmd_summary")
    save(stats_rows(se,["ko"],["log2FC"]),"nmd_expression_summary")
    rows=[]
    for dataset,tab,col,ref,states in [
        ("GSE269272",human,"state","hPSC",("ectoderm","mesoderm","endoderm")),
        ("GSE153455",nmd.query("chase_h==3"),"geno","WT",("Smg5","Smg6")),
        ("GSE153455 6h",nmd.query("chase_h==6"),"geno","WT",("Smg5","Smg6")),
    ]:
        for st in states:
            a=tab[tab[col]==ref].set_index("gene")
            b=tab[tab[col]==st].set_index("gene")
            pair=a[["half_life","k_per_h"]].join(b[["half_life","k_per_h"]],rsuffix="_other",how="inner")
            rows.append(dict(dataset=dataset,reference=ref,comparison=st,n=len(pair),
                        reference_median_h=pair.half_life.median(),comparison_median_h=pair.half_life_other.median(),
                        cliff_delta=L.cliffs_delta(pair.half_life.values,pair.half_life_other.values),
                        median_rate_difference=(pair.k_per_h-pair.k_per_h_other).median(),
                        fraction_longer_in_comparison=(pair.half_life_other>pair.half_life).mean()))
    save(pd.DataFrame(rows),"legacy_matched")
    go=L.load_gmt(str(ROOT/"cache/genesets/go_bp_2023.gmt"))
    wt=nmd.query("geno=='WT' and chase_h==3").merge(se.query("ko=='Smg5'")[["gene","wt_cpm"]],on="gene")
    wt=wt[wt.wt_cpm>0]
    keys=["Stem Cell Development (GO:0048864)","Endoderm Development (GO:0007492)",
          "Mesoderm Development (GO:0007498)","Ectoderm Development (GO:0007398)","Placenta Development (GO:0001890)"]
    save(pd.DataFrame([{"term":t,"eligible_background":len(wt),
           "programme_genes":wt.gene.isin([g.upper() for g in go.get(t,[])]).sum(),
           "minimum_required":8} for t in keys]),"priming_coverage")
    p=read("reports/figure_data/protein_paired.tsv.gz")
    p["self_half_life_h"]=np.log(2)/p.self_rate
    p["exit_half_life_h"]=np.log(2)/p.exit_rate
    groups=[("All paired",p),("Both R2≥0.7",p.query("self_r2>=.7 and exit_r2>=.7"))]
    summaries=[]
    for label,g in groups:
        w=wilcoxon(g.delta_per_h)
        summary=stats_rows(g.assign(group=label),["group"],
         ["self_rate","exit_rate","delta_per_h","self_half_life_h","exit_half_life_h"])
        summary["wilcoxon_W"]=w.statistic
        summary["p"]=w.pvalue
        summary["fraction_increased"]=(g.delta_per_h>0).mean()
        summaries.append(summary)
    save(pd.concat(summaries),"protein_descriptive")
    r=read("reports/figure_data/nmd_retention.tsv.gz")
    save(stats_rows(r,["genotype","chase"],["WT","KO","difference"]),"retention_descriptive")


def shared_and_offsets():
    d, blocks = F.read_human("tpm")
    cd, _ = F.read_human("count")
    ids=d.ENSG_ID.notna() & d.GNAME.notna()
    sym=d[ids].groupby("ENSG_ID").GNAME.first().str.upper()
    summed=d[ids].groupby("ENSG_ID")[list(d.columns[5:])].sum()
    shared=summed.loc[summed.min(axis=1)>=1]
    cardinal=[{"stage":"TPM transcript rows","n":len(d)},{"stage":"count transcript rows","n":len(cd)},
              {"stage":"annotated shared-reference TPM rows","n":int(ids.sum())},
              {"stage":"unique annotated ENSG IDs","n":len(summed)},{"stage":"primary shared genes","n":len(shared)}]
    s0={}
    rates={}
    for state,times in blocks.items():
        s0[state]=shared[times[0]].mean(axis=1)
        raw=(np.log(shared[times[0]]).mean(axis=1)-np.log(shared[times[8]]).mean(axis=1))/8
        rates[state]=raw-raw.median()
    x=pd.DataFrame(rates).add_prefix("relative_").join(pd.DataFrame(s0).add_prefix("t0_tpm_"))
    x["gene"]=sym[x.index]
    x["length_nt"]=x.gene.map(importlib.import_module("04_energetics").gene_lengths())
    save(x.reset_index(),"shared_gene_rates_baselines")
    card=pd.DataFrame(cardinal+[{"stage":"primary shared genes with RefGene lengths","n":x.length_nt.count()}])
    save(card,"human_filter_counts")
    archived=read("reports/figure_data/human_genes.tsv.gz")
    for state in F.STATES:
        y=archived[archived.state==state].set_index("ENSG_ID").relative_decline
        assert np.allclose(y,x[f"relative_{state}"],atol=1e-10)
    old=read("results/turnover_rates.csv.gz")
    top=read("results/regulator_top_tfs.tsv")
    keep=set(top.gene)|{"POU3F1","SGF29","IRF2BP1","CDK7","CXXC5","USP2","FEZF1"}
    names=pd.DataFrame({"gene": sorted(keep)}).merge(top[["gene","annotation"]],how="left")
    names=names.merge(x.reset_index(),on="gene",how="left")
    for state in F.STATES:
        original=old[old.state.str.lower()==state.lower()][["gene","half_life","k_per_h","t0_tpm"]]
        names=names.merge(original.rename(columns=lambda c: c if c=="gene" else f"legacy_{c}_{state}"),on="gene",how="left")
    save(names,"regulators_cross_state")
    rows=[]
    for st in F.STATES[1:]:
        diff=x.relative_hPSC-x[f"relative_{st}"]
        rows.append(dict(comparison=st,n=len(diff),median=diff.median(),mean=diff.mean(),
                         q25=diff.quantile(.25),q75=diff.quantile(.75)))
    save(pd.DataFrame(rows),"relative_paired")
    panel=read("reports/figure_data/human_classes.tsv").query("input=='tpm' and cutoff==1 and start_h==0 and end_h==8")
    contrasts=[]
    for label,g in panel.groupby("class"):
        hp=g.set_index("state").excess.get("hPSC",np.nan)
        for r in g.itertuples():
            contrasts.append(dict(category=label,state=r.state,n=r.n_genes,excess=r.excess,
                                  hPSC_minus_state=hp-r.excess,hPSC_over_state=hp/r.excess if hp>0 and r.excess>0 else np.nan))
    save(pd.DataFrame(contrasts),"regulator_state_contrasts")
    use=x.dropna(subset=["length_nt"])
    terms=[]
    for state in ("hPSC","Endoderm"):
        n=200000*use[f"t0_tpm_{state}"]/use[f"t0_tpm_{state}"].sum()
        e=4*use.length_nt
        r=use[f"relative_{state}"]
        # Enforce nonnegative rates across the entire observed shared gene set.
        cmin=-x[f"relative_{state}"].min()
        terms.append(dict(state=state,n=len(use),c_min_h1=cmin,A=np.dot(n*e,r),
                          B=np.dot(n,e),P_min_admissible=np.dot(n*e,r+cmin),
                          baseline_tpm=use[f"t0_tpm_{state}"].sum()))
    t=pd.DataFrame(terms).set_index("state")
    save(t.reset_index(),"offset_coefficients")
    e_h,e_d=np.meshgrid(np.linspace(0,2,81),np.linspace(0,2,81))
    h,d=t.loc["hPSC"],t.loc["Endoderm"]
    ratio=(h.P_min_admissible+h.B*e_h)/(d.P_min_admissible+d.B*e_d)
    save(pd.DataFrame({"hPSC_extra":e_h.ravel(),"endoderm_extra":e_d.ravel(),"cost_ratio":ratio.ravel()}),"offset_grid")
    for target in (1,2.27):
        safe=(target*(d.P_min_admissible+d.B*e_d[0,0])-h.P_min_admissible)/h.B
        assert np.isclose((h.P_min_admissible+h.B*safe)/d.P_min_admissible,target)
    return e_h,e_d,ratio,t


def recover_nulls():
    """Expose the exact draws made by the unchanged analysis functions."""
    L_module = importlib.import_module("02e_regulator_mechanism")
    output = []
    scratch = F.DATA
    before = L.RESULTS
    wanted = {F.human.__code__: "Revised", L_module.matched_excess.__code__: "Legacy"}
    def trace(frame,event,arg):
        version=wanted.get(frame.f_code)
        if version is None:
            return None
        d=frame.f_locals
        if version=="Revised" and event=="line" and "null" in d and "focal" in d:
            key=(d["kind"],d["cutoff"],d["state"],d["start"],d["end"],d["label"])
            if key not in seen and d["members"].sum()>=3:
                # Record at append after the current focal statistic has been assigned.
                if frame.f_lineno==append_line:
                    seen.add(key)
                    output.extend((version,*key,i,float(x)) for i,x in enumerate(d["null"]))
        if version=="Legacy" and event=="return" and isinstance(arg,dict):
            label=frame.f_back.f_locals["name"]
            output.extend((version,"tpm",np.nan,"hPSC",0,8,label,i,float(x))
                          for i,x in enumerate(d["null"]))
        return trace
    import inspect
    lines,first=inspect.getsourcelines(F.human)
    append_line=first+next(i for i,line in enumerate(lines) if "effects.append" in line)
    seen=set()
    with tempfile.TemporaryDirectory() as tmp:
        F.DATA=Path(tmp)
        L.RESULTS=tmp
        shutil.copy(ROOT/"results/turnover_rates.csv.gz",tmp)
        try:
            sys.settrace(trace)
            F.human()
            L_module.main()
        finally:
            sys.settrace(None)
            F.DATA=scratch
            L.RESULTS=before
    draws=pd.DataFrame(output,columns=["version","input","cutoff","state","start_h","end_h","category","draw","median"])
    keys = ["input","cutoff","state","start_h","end_h","category"]
    new=draws.query("version=='Revised'").groupby(keys)["median"]
    reported=read("reports/figure_data/human_classes.tsv").rename(columns={"class":"category"}).set_index(keys)
    assert len(new)==len(reported)
    assert (new.size()==999).all()
    assert np.allclose(new.quantile(.025)-new.median(),reported.null_lo.reindex(new.median().index),atol=1e-10)
    legacy=draws.query("version=='Legacy'").groupby("category")["median"].median()
    source=read("results/regulator_classes.tsv").set_index("class")
    assert np.allclose(legacy,source.matched_null_median.reindex(legacy.index),atol=1e-12)
    draws.to_csv(O/"regulator_null_draws.tsv.gz",sep="\t",index=False)


def figures(offsets):
    e_h,e_d,ratio,t=offsets
    e=read("results/energetics_summary.tsv")
    b=read("reports/figure_data/birket.tsv").set_index("state")
    contexts=read("reports/figure_data/published_context.tsv")
    for col in ["oxphos","glycolysis","total"]:
        h,n=b.loc["hESC",col],b.loc["NSC",col]
        contexts.loc[len(contexts)]=["Birket derived",col+" ratio hESC/NSC",h/n,"ratio","common protein basis"]
        contexts.loc[len(contexts)]=["Birket derived",col+" difference hESC − NSC",h-n,"pmol ATP/min/10 µg protein","common protein basis"]
        contexts.loc[len(contexts)]=["Birket derived",col+" differentiation change",(n-h)/h*100,"percent","relative to hESC"]
    save(contexts,"published_energy_comparisons")
    plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    fig,axs=plt.subplots(2,3,figsize=(12,6.5),layout="constrained")
    a,b,c,d,g,p=axs.flat
    s=np.geomspace(.01,1,101)
    rows=[]
    for window in (1,4,8):
        beta=-np.log(s)/window
        flux=1000*.15*beta/(.15+beta)
        a.plot(1-s,beta,label=f"{window} h")
        b.plot(1-s,flux,label=f"{window} h")
        rows.append(pd.DataFrame({"window_h":window,"survival":s,"suppression":1-s,
                    "power_per_occupied_over_epsilon_h1":beta,"power_over_epsilon_h1":flux}))
    save(pd.concat(rows),"cost_persistence_curves")
    a.set(xlabel="Suppression probability",ylabel="Cost / ε per occupied record (h⁻¹)",title="A  Expenditure per record")
    b.set(xlabel="Suppression probability",ylabel="Total power / ε (records/h)",title="B  Total expenditure")
    a.legend(); b.legend()
    surface=c.pcolormesh(e_h,e_d,ratio,vmin=0,vmax=4,cmap="viridis",shading="auto")
    cs=c.contour(e_h,e_d,ratio,levels=[1,2.27],colors=["white","#ffb15a"])
    c.clabel(cs,fmt="%g"); fig.colorbar(surface,ax=c,label="hPSC / endoderm")
    c.set(xlabel="hPSC offset above minimum (h⁻¹)",ylabel="Endoderm offset above minimum (h⁻¹)",title="C  Offset sensitivity")
    d.bar(e.state,e.atp_per_stored_tpm,color="#605592")
    d.set(ylabel="ATP-equivalent/h per stored TPM",title="D  Historical maintenance index")
    r=read("reports/figure_data/human_classes.tsv").query("input=='tpm' and cutoff==1 and start_h==0 and end_h==8")
    classes=["Pol II regulation","Chromatin organisation","Chromatin remodelling"]
    for i,(state,data) in enumerate(r.groupby("state")):
        vals=data.set_index("class").loc[classes]
        g.scatter(vals.excess,np.arange(3)+(i-1.5)*.13,label=state,s=15)
    g.set_yticks(range(3),["Pol II","Chromatin org.","Chromatin remod."])
    g.set(xlabel="Matched excess (h⁻¹)",title="E  Regulatory RNA classes")
    g.legend(fontsize=6)
    v=contexts[contexts.result.str.contains("sensitive oxygen flux")]
    for i,(state,grp) in enumerate(v.groupby(v.result.str.split().str[0])):
        p.bar(np.arange(3)+(i-.5)*.35,grp.value,width=.35,label=state)
    p.set_xticks(range(3),["Translation","DNA/RNA","Proteasome"])
    p.set(ylabel="pmol O₂/min/10 µg protein",title="F  Inhibitor-sensitive respiration")
    p.legend(fontsize=7)
    for fmt in ["pdf","svg","png"]:
        fig.savefig(H/f"figures/candidates/consolidation.{fmt}",dpi=300)


if __name__=="__main__":
    expression()
    kinetics()
    offsets=shared_and_offsets()
    recover_nulls()
    figures(offsets)
