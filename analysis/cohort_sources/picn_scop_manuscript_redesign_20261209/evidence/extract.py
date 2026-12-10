"""Extract manuscript contrasts without changing any frozen fit or historical score."""
from pathlib import Path
from dataclasses import replace
import sys
import numpy as np
import pandas as pd

O = Path(__file__).resolve().parent
W = O.parents[1]
AUD = W / "picn_increment_audit_20261209"
T = W / "picn_targeted_validation"
def read(p, **kw):
    return pd.read_csv(p, sep="\t", **kw)
def save(data, name):
    data.to_csv(O / (name + ".tsv"), sep="\t", index=False, na_rep="NA", lineterminator="\n")
def ci(x):
    v = np.asarray(x, float)
    rng = np.random.default_rng(20261209)
    samples = v[rng.integers(len(v), size=(10000, len(v)))].mean(axis=1)
    return dict(n=len(v), mean=v.mean(), ci_lo=np.quantile(samples,.025), ci_hi=np.quantile(samples,.975))

def fixed_reference():
    src=read(AUD/"units/ASMC_all.tsv.gz",dtype={"donor":str})
    d=src[(src.arm=="Combined") & (src.endpoint=="paired_change") & src.model.isin(["fixed","zero"])].copy()
    d["direction"]=d.off.map({"A":"omit_IL13","B":"omit_IL17A"})
    both=d.groupby(["donor","Q","model"],as_index=False).MSE.mean().assign(direction="both")
    d=pd.concat([d,both],ignore_index=True)
    key=["donor","direction"]
    real=d.query("Q=='true' and model=='fixed'").set_index(key).MSE
    z=d.query("Q=='true' and model=='zero'").set_index(key).MSE
    swap=d.query("Q=='swap' and model=='fixed'").set_index(key).MSE
    perm=d[d.Q.str.fullmatch(r"\d+") & (d.model=="fixed")].groupby(key).MSE
    assert (perm.size()==32).all()
    vals=pd.concat([real.rename("real"),z.rename("zero"),swap.rename("swapped"),perm.mean().rename("shuffled"),
                   perm.std().rename("shuffle_sd"),perm.min().rename("shuffle_min"),perm.max().rename("shuffle_max")],axis=1).reset_index()
    save(vals,"f2_errors")
    df=vals.melt(id_vars=key+["real"],value_vars=["zero","shuffled","swapped"],var_name="comparator",value_name="benchmark")
    df["difference"]=df.real-df.benchmark
    save(df,"f2_differences")
    summaries=pd.DataFrame([dict(direction=direction,comparator=cm,**ci(g.difference)) for (direction,cm),g in df.sort_values("donor").groupby(["direction","comparator"])])
    old=read(AUD/"units/ASMC_paired_summary.tsv")
    for dim,row in summaries[summaries.direction=="both"].set_index("comparator").iterrows():
        r=old[(old.endpoint=="paired_change")&(old.metric=="MSE")&(old.left=="true/fixed")&(old.right=={"zero":"true/zero","shuffled":"row_permuted/fixed","swapped":"swap/fixed"}[dim])].iloc[0]
        np.testing.assert_allclose(row[["mean","ci_lo","ci_hi"]].astype(float),r[["mean","ci_lo","ci_hi"]].astype(float),atol=1e-12)
    save(summaries,"f2_ci")
    q=read(T/"results/frozen_dictionary.tsv.gz").query("role=='evaluate'").set_index("targetENSG")
    gg=read(T/"results/observed_endpoints.tsv.gz",dtype={"donor":str})
    maps=read(T/"data/probe_mapping.tsv").dropna(subset=["targetENSG","targetHGNC"]).drop_duplicates("targetENSG").set_index("targetENSG").targetHGNC
    # Selection before examining any outcome: 12 greatest absolute training effects per direction;
    # use their ordered union for both directions. No validation donor contributes to the display set.
    disp=list(dict.fromkeys([g for col in ["A","B"] for g in q[col].abs().sort_values(ascending=False,kind="stable").head(12).index]))
    checks=[];rows=[]
    for code,tag in [("A","omit_IL13"),("B","omit_IL17A")]:
        ref=-q[code]
        mat=gg[gg.off==code].pivot(index="gene",columns="donor",values="truth_delta").loc[q.index]
        for unit in mat:
            corr=mat[unit].corr(ref)
            checks.append(dict(donor=unit,direction=tag,pearson=corr,n_eval=len(mat)))
            mse=((mat[unit]-ref)**2).mean()
            np.testing.assert_allclose(mse,real.loc[unit,tag],atol=1e-13)
        for gene in disp:
            for unit,value in {"Reference":ref[gene],**mat.loc[gene].to_dict()}.items():
                rows.append(dict(direction=tag,gene=maps.get(gene,gene),gene_id=gene,gene_order=disp.index(gene)+1,unit=unit,value=value))
    save(pd.DataFrame(rows),"f2_heatmap");save(pd.DataFrame(checks),"f2_correlation")

def pools():
    v="train_gate_repair"
    names={"Indep_OLS":"Independent","OLS_exact":"OLS","Full_PICN":"Full"}
    err=read(AUD/"openpool/errors.tsv.gz",dtype={"donor":str}).query("version==@v and Q=='true'").rename(columns={"model":"method"})
    ranks=read(AUD/"openpool/recovery.tsv.gz",dtype={"donor":str}).query("version==@v and Q=='true'")
    keys=["donor","query","arm","method","K"]
    d=err[err.method.isin(names)].merge(ranks,on=keys,validate="one_to_one",suffixes=("","_y"))
    assert len(d)==22*3*3 and (d.K==30).all() and (d.eligible==30).all()
    d=d.rename(columns={"mse":"MSE","mae":"MAE","fractional_recall":"recall"})
    d["method"]=d.method.map(names)
    save(d[keys+["MSE","MAE","recall","AP","AUROC"]],"f3_openpool")
    stats=[]
    for arm,g in d.groupby("arm"):
        for metric in ("MSE","recall","AP"):
            p=g.pivot(index="donor",columns="method",values=metric).sort_index()
            for a,b in [("OLS","Independent"),("Full","OLS")]:
                stats.append(dict(arm=arm,metric=metric,left=a,right=b,**ci(p[a]-p[b])))
    save(pd.DataFrame(stats),"f3_paired_ci")

def boundaries():
    src=read(AUD/"units/other_real_all.tsv.gz")
    st=src[(src.task.isin(["GSE96694","GSE96695"])) & (src.Q=="real") & (src.endpoint=="WT_minus_KO") & (src.model!="zero")].copy()
    st["method"]=st.model.map({"common_Q1":"Common Q1","KO_zero":"State gate","state_aware":"Estimated QR"})
    save(st.rename(columns={"task":"series","unit":"fold"})[["series","fold","method","MSE","MAE"]],"f4_st2")
    ds=read(AUD/"units/glial_all.tsv")
    design=read(W/"results/picn_v04/perturbation_design.tsv")
    ds["method"]=np.where(ds.Q=="real",ds.model,"shuffled")
    ds=ds.groupby(["arm","gsm","method"],as_index=False)[["MSE","MAE"]].mean().merge(design,on="arm",validate="many_to_one")
    assert ds[["arm","gsm"]].drop_duplicates().shape[0]==12
    save(ds,"f4_glia")
    ext=read(W/"picn_four_figure_run_20261209/application/source_data/orthogonal_correspondence.tsv")
    ext["delta_MSE"]=ext.fixed_reference_mse-ext.null_mse
    save(ext,"f4_external")
    sys.path.insert(0,str(W/"picn_manuscript_draft/rc2/src"))
    from picn_core.example import example_fit
    from picn_core import virtual_intervention
    fit=example_fit();m=fit["model"]
    direction=m.theta*0
    direction["MG>MG|Tgfb1:Tgfbr1_Tgfbr2"]=1/np.sqrt(2);direction["MG>MG|Tgfb1:Eng"]=-1/np.sqrt(2)
    np.testing.assert_allclose(m.null.values@m.null.values.T@direction,direction,atol=1e-10)
    alt=replace(m,theta=m.theta+direction)
    rows=[]
    for selector,kwargs in [
        ("MG ligand",dict(kind="ligand",target="Tgfb1",cell="MG")),
        ("MG receptor",dict(kind="receptor",target="Tgfbr2",cell="MG")),
        ("one edge",dict(kind="edge",target="MG>MG|Tgfb1:Tgfbr1_Tgfbr2"))]:
        r=virtual_intervention(m,conditions=["MCAO"],**kwargs)
        alt_r=virtual_intervention(alt,conditions=["MCAO"],**kwargs)
        J=r["delta_weights"];N=m.null.to_numpy()
        proj=J@N
        gap=np.linalg.norm(proj,axis=-1)
        norm=np.linalg.norm(J,axis=-1)
        idx=norm>0
        est=gap<=1e-10*norm
        assert np.array_equal(est,r["delta_identifiable"].values)
        rows.append(dict(selector=selector,all_null_max=abs(proj).max(),null_row_norm_max=gap.max(),relative_gap_max=(gap[idx]/norm[idx]).max(),witness_gap=abs(r["delta_response"]-alt_r["delta_response"]).values.max(),tolerance=1e-10,identifiable=est.all(), n_null=N.shape[1],n_channels=N.shape[0],witness_norm=np.linalg.norm(direction),baseline_gap=abs(r["baseline_prediction"]-alt_r["baseline_prediction"]).values.max(),covered_edges="|".join(r["covered_edges"]),uncovered_edges="|".join(r["uncovered_edges"]),output_unit="receiver TMM log2CPM condition contrast"))
    save(pd.DataFrame(rows),"f4_geometry")
if __name__=="__main__":
    fixed_reference()
    pools()
    boundaries()

