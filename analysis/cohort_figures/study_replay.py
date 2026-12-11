"""Recompute submission endpoints on the original axes. Only fit arms use query information."""
from pathlib import Path
from dataclasses import replace
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from picn_core import estimate_response, virtual_intervention
from openpool import score as score_pool
from archived_math import simulation, tissue_fit, perm_indices, ci, normalize, transform


def read_asset(data, name, **options):
    return pd.read_csv(data/(name+".tsv.gz"),sep="\t",**options)


def asmc(raw, data):
    m=read_asset(data,"asmc_split",dtype={"donor":str}).set_index("gsm")
    assert not set(m.query("split=='train'").donor)&set(m.query("split=='holdout'").donor)
    train=m[m.role.eq("training")]
    assert len(train)==135 and train.donor.nunique()==45
    raw=pd.read_csv(raw,index_col=0,low_memory=False)
    signal=raw[[s+".AVG_Signal" for s in m.well]].set_axis(m.index,axis=1)
    z0=np.log2(signal.clip(lower=1));del signal
    det=raw[[s+".Detection Pval" for s in train.well]].set_axis(train.index,axis=1)
    keep=np.logical_or.reduce([(det[g.index]<.01).sum(axis=1)>=23 for _,g in train.groupby("arm")])
    ann=read_asset(data,"asmc_annotation").set_index("probeID")
    probes=ann.loc[ann.index.intersection(z0.index[keep])]
    reference=np.sort(z0.loc[probes.index[probes.gene_role=="infer"],train.index].to_numpy(),axis=0).mean(axis=1)
    z=transform(z0,probes,reference)
    pairs=train.reset_index().pivot(index="donor",columns="arm",values="gsm")
    def training_response(arm):
        return (z[pairs[arm]].to_numpy()-z[pairs.Vehicle].to_numpy()).mean(axis=1)
    q=pd.DataFrame({"A":training_response("IL13"),"B":training_response("IL17")},index=z.index)
    roles=probes.drop_duplicates("targetENSG").set_index("targetENSG").loc[q.index,"gene_role"]
    abundance=z[train[train.arm=="Vehicle"].index].mean(axis=1).to_numpy()
    held=m[m.split=="holdout"].reset_index().pivot(index="donor",columns="arm",values="gsm")
    responses={arm:z[held[arm]].to_numpy()-z[held.Vehicle].to_numpy() for arm in ("IL13","IL17","Combined")}
    return q,roles,abundance,held.index,responses


def figure_one(q,roles,abundance,donors,response,data):
    ee=roles.eq("evaluate");genes=q.index[ee];a=q.to_numpy()
    assert len(genes)==4470 and len(donors)==22
    obs=np.stack([response[k][ee]-response["Combined"][ee] for k in ("IL17","IL13")])
    tags=["omit_IL13","omit_IL17A"];pred=-a[ee].T
    draw=[]
    for seed in range(146374,146406):
        shuffled=-a[perm_indices(roles.to_numpy(),abundance,seed)][ee].T
        draw.append(((obs-shuffled[:,:,None])**2).mean(axis=1))
    def with_both(x):return np.concatenate([x,x.mean(axis=0,keepdims=True)],axis=0)
    draws=np.stack([with_both(x) for x in draw])
    errors={"real":with_both(((obs-pred[:,:,None])**2).mean(axis=1)),
            "zero":with_both((obs**2).mean(axis=1)),
            "swapped":with_both(((obs-pred[::-1,:,None])**2).mean(axis=1)),
            "shuffled":draws.mean(0),"shuffle_sd":draws.std(axis=0,ddof=1),
            "shuffle_min":draws.min(0),"shuffle_max":draws.max(0)}
    err=pd.DataFrame([dict(donor=d,direction=tag,**{k:v[i,j] for k,v in errors.items()})
                      for j,d in enumerate(donors) for i,tag in enumerate(tags+["both"])])
    diff=err.melt(id_vars=["donor","direction","real"],value_vars=["zero","shuffled","swapped"],var_name="comparator",value_name="benchmark")
    diff["difference"]=diff.real-diff.benchmark
    intervals=pd.DataFrame([dict(direction=direction,comparator=k,**ci(g.difference)) for (direction,k),g in diff.sort_values("donor").groupby(["direction","comparator"])])
    heat=[];scatter=[];unit=[]
    display=list(dict.fromkeys(g for col in ("A","B") for g in q.loc[ee,col].abs().sort_values(ascending=False,kind="stable").head(12).index))
    symbols=read_asset(data,"asmc_symbols").dropna().drop_duplicates("targetENSG").set_index("targetENSG").targetHGNC
    for i,(tag,label) in enumerate(zip(tags,["Omit IL-13","Omit IL-17A"])):
        ref=pred[i];y=obs[i];avg=y.mean(axis=1)
        r=np.corrcoef(avg,ref)[0,1];rho=spearmanr(avg,ref).statistic;r2=1-np.mean((avg-ref)**2)/np.var(avg)
        scatter.extend(dict(arm=label,gene=k,observed=o,predicted=v,r=r,rho=rho,r2=r2) for k,o,v in zip(genes,avg,ref))
        for j,gene in enumerate(display,1):
            k=genes.get_loc(gene)
            for donor,value in zip(["Reference",*donors],[ref[k],*y[k]]):
                heat.append(dict(direction=tag,gene=symbols.get(gene,gene),gene_id=gene,gene_order=j,unit=donor,value=value))
        top=np.abs(ref)>=np.quantile(np.abs(ref),.8)
        for j,donor in enumerate(donors):
            actual=y[:,j]
            for name,v in [("Matched",ref),("Wrong ligand",pred[1-i]),("Zero",np.zeros_like(ref))]:
                nonzero=name!="Zero"
                unit.append(dict(arm=label,donor=donor,model=name,mse=np.mean((actual-v)**2),mae=np.mean(np.abs(actual-v)),
                      pearson_r=np.corrcoef(actual,v)[0,1] if nonzero else np.nan,spearman_rho=spearmanr(actual,v).statistic if nonzero else np.nan,
                      sign_all=np.mean(np.sign(actual)==np.sign(v)) if nonzero else .5,
                      sign_top20=np.mean(np.sign(actual[top])==np.sign(v[top])) if nonzero else .5))
    return dict(f2_errors=err,f2_ci=intervals,f2_differences=diff,f2_heatmap=pd.DataFrame(heat),
                asmc_gene_scatter=pd.DataFrame(scatter),asmc_donor_enriched=pd.DataFrame(unit))


def figure_three(q,roles,donors,y,data):
    with np.load(data/"asmc30_design.npz",allow_pickle=False) as design:
        Q=pd.DataFrame(design["Q"],index=design["genes"],columns=design["ligands"])
        role=roles.loc[Q.index];np.testing.assert_array_equal(role,design["roles"])
        index=q.index.get_indexer(Q.index)
        assert (index>=0).all() and Q.shape[1]==30
        np.testing.assert_allclose(Q[["IL13","IL17A"]],q.loc[Q.index,["A","B"]],atol=1e-10,rtol=0)
        units,summary=score_pool(Q,role,design["nichenet"],{a:v[index] for a,v in y.items()},donors)
    candidates=read_asset(data,"native_scores",dtype={"unit":str})
    keys=["dataset","unit","target","method"]
    if candidates.duplicated(keys+["candidate"]).any() or not np.isfinite(candidates.score).all():
        raise ValueError("Duplicate candidate or nonfinite native score")
    grouped=candidates.groupby(keys)
    assert grouped.positive.sum().eq(1).all()
    candidates["rank"]=grouped.score.rank(ascending=False,method="average")
    candidates["n_candidates"]=grouped.candidate.transform("size")
    n=candidates.loc[candidates.positive,keys+["rank","n_candidates"]].copy()
    n["top1"]=(n["rank"]==1).astype(int);n["top3"]=(n["rank"]<=3).astype(int)
    n["mrr"]=1/n["rank"];n["pct_rank"]=1-(n["rank"]-1)/(n.n_candidates-1)
    summary_n=n.groupby(["dataset","target","method","n_candidates"]).agg(n_units=("unit","count"),top1=("top1","mean"),
        top3=("top3","mean"),median_rank=("rank","median"),mrr=("mrr","mean"),mean_pct_rank=("pct_rank","mean")).reset_index()
    return dict(openpool30_extended_units=units,openpool30_extended_summary=summary,native_multicohort_units=n,native_multicohort_summary=summary_n)


def st2(ds,raw,data,folder):
    m=read_asset(data,ds+"_folds").set_index("gsm")
    d=pd.read_csv(raw,sep="\t",low_memory=False).dropna(subset=["ID_REF"])
    d.ID_REF=d.ID_REF.str.strip();d=d.set_index("ID_REF",verify_integrity=True)
    mp=read_asset(data,ds+"_probe_mapping",dtype={"Entrez_Gene_ID":str}).set_index("ID_REF").Entrez_Gene_ID.reindex(d.index)
    raw_expr=pd.DataFrame({k:d[v] for k,v in m.author_id.items()});detect={}
    for k,v in m.author_id.items():
        j=d.columns.get_loc(v);assert d.columns[j+1].startswith("Detection Pval");detect[k]=d.iloc[:,j+1]
    detect=pd.DataFrame(detect);scores=[];summary=[];scatter=[]
    cell={"GSE96695":"BMMC","GSE96694":"BMB"}[ds]
    for fold in (1,2,3):
        tr=m[m.fold!=fold];te=m[m.fold==fold]
        assert len(tr)==8 and len(te)==4 and not set(tr.unit)&set(te.unit)
        z,_=normalize(raw_expr,list(tr.index))
        keep=(detect[tr.index].lt(.01).sum(axis=1)>=3)&mp.str.fullmatch("[0-9]+",na=False)
        expr=z.loc[keep].groupby(mp[keep]).mean()
        f=estimate_response(expr[tr.index],tr[["unit","x","r"]],assay="log_array",block="unit",output=folder/ds/str(fold)).set_index("gene_id").loc[expr.index]
        np.testing.assert_allclose(f.QR, f.Q1-f.Q0,atol=1e-10,rtol=0)
        def held(r):
            samples=te[te.r.eq(r)].reset_index().set_index("x").gsm
            return expr[samples.at[1]]-expr[samples.at[0]]
        wt,ko=held(1),held(0);obs=wt-ko
        for method,pred in [("Common Q1",0.),("State gate",f.Q1),("Estimated QR",f.QR)]:
            err=obs-pred;scores.append(dict(series=ds,fold=fold,method=method,MSE=np.mean(err**2),MAE=np.mean(np.abs(err))))
        v=f.QR;r=np.corrcoef(obs,v)[0,1];rho=spearmanr(obs,v).statistic;r2=1-np.mean((obs-v)**2)/np.var(obs)
        top=v.abs()>=np.quantile(v.abs(),.8)
        summary.append(dict(series=ds,cell=cell,fold=fold,pearson_r=r,spearman_rho=rho,sign_top20=np.mean(np.sign(obs[top])==np.sign(v[top])),
            mse_wt=np.mean((wt-f.Q1)**2),mse_ko_ungated=np.mean((ko-f.Q1)**2),mse_ko_gated=np.mean((ko-f.Q0)**2)))
        if fold==1:
            scatter.extend(dict(cell=cell,series=ds,fold=fold,gene_id=g,observed=o,predicted=p,r=r,rho=rho,r2=r2) for g,o,p in zip(expr.index,obs,v))
    return {"f4_st2":pd.DataFrame(scores),"st2_enriched":pd.DataFrame(summary),"st2_gene_scatter":pd.DataFrame(scatter)}


def external(data):
    effects=read_asset(data,"external_effects")
    keys=["check","role","series","contrast","gsm","reference_label"]
    if effects.duplicated(keys+["gene"]).any():raise ValueError("Duplicated external gene")
    rows=[]
    for key,group in effects.groupby(keys,sort=False):
        o=group.observed.to_numpy();r=group.ref.to_numpy()
        row=dict(zip(keys,key));row["reference"]=row.pop("reference_label")
        mse=np.mean((o-r)**2);null=np.mean(o**2)
        row.update(n=len(group),spearman=spearmanr(o,r).statistic,cosine=(o@r)/(np.linalg.norm(o)*np.linalg.norm(r)),
                   same_direction=np.mean(np.sign(o)==np.sign(r)),fixed_reference_mse=mse,null_mse=null,delta_MSE=mse-null)
        rows.append(row)
    return pd.DataFrame(rows)
