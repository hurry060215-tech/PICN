"""Replay only the frozen reference swaps and asthma-stratified donor folds."""
import csv,gzip,hashlib
import numpy as np
import pandas as pd
from archived_math import transform

def reference_scores(data,genes,donors,arms):
    rows=[]
    endpoints={"ref_ASMC":("GSE146374","combined_response"),"ref_combo":("GSE123603","combined_response"),
               "ref_IL4":("GSE46903","paired_IL4"),"ref_increment":("GSE46903","IL4_increment")}
    for stem,(series,ep) in endpoints.items():
        with np.load(data/(stem+".npz"),allow_pickle=False) as z:
            ii=z["inference"];ee=~ii
            if series=="GSE146374":
                idx=genes.get_indexer(z["genes"]);assert (idx>=0).all()
                y=arms["Combined"][idx];units=donors
            else:y=z["observed"];units=z["units"]
            for ref in ("matched","study_pool","fibroblast"):
                if ref not in z:continue
                Q=z[ref];b=np.linalg.lstsq(Q[ii],y[ii],rcond=None)[0]
                def record(e,endpoint):
                    for n,u in enumerate(units):
                        rows.append(dict(dataset=series,endpoint=endpoint,unit=u,reference=ref,
                            mse=(e[...,n]**2).mean(),mae=np.abs(e[...,n]).mean(),n_infer=int(sum(ii)),n_eval=int(sum(ee))))
                record(Q[ee]@b-y[ee],ep)
                if series=="GSE146374":
                    delta=np.stack([-Q[ee,k,None]*b[k]-(arms[keep][idx][ee]-y[ee]) for k,keep in enumerate(["IL17","IL13"])])
                    record(delta,"conditional_omission")
    return pd.DataFrame(rows)

def context_scores(matrix_path,raw_path,data):
    from study_replay import read_asset
    with gzip.open(matrix_path,"rt",encoding="utf-8") as f:
        for row in csv.reader(f,delimiter="\t"):
            if not row:continue
            if row[0]=="!Sample_geo_accession":gsms=row[1:]
            if row[0]=="!Sample_characteristics_ch1" and row[1].startswith("asthma: "):
                asthma=pd.Series([v.split(": ",1)[1] for v in row[1:]],index=gsms);break
        else:raise ValueError("Missing GEO asthma phenotype")
    m=read_asset(data,"asmc_split",dtype={"donor":str}).set_index("gsm");m["asthma"]=asthma.reindex(m.index)
    assert set(m.asthma)=={"Yes","No"} and (m.groupby("donor").asthma.nunique()==1).all()
    train=m[m.split=="train"].drop_duplicates("donor").set_index("donor").copy()
    for _,grp in train.groupby("asthma"):
        ids=sorted(grp.index,key=lambda x:hashlib.sha256(("PICN-asthma-v1|"+x).encode()).hexdigest())
        train.loc[ids,"fold"]=np.arange(len(ids))%5+1
    ann=read_asset(data,"asmc_annotation").set_index("probeID")
    raw=pd.read_csv(raw_path,index_col=0,low_memory=False)
    x=np.log2(raw[[s+".AVG_Signal" for s in m.well]].set_axis(m.index,axis=1).clip(lower=1))
    det=raw[[s+".Detection Pval" for s in m.well]].set_axis(m.index,axis=1);del raw
    rows=[]
    def score(ids,query,scheme_list,label,fold):
        tr=m[m.donor.isin(ids)&m.arm.ne("Combined")]
        k=int(np.ceil(len(ids)*.5));keep=np.logical_or.reduce([(det[g.index]<.01).sum(axis=1)>=k for _,g in tr.groupby("arm")])
        mp=ann.loc[ann.index.intersection(det.index[keep])]
        ref=np.sort(x.loc[mp.index[mp.gene_role=="infer"],tr.index].to_numpy(),axis=0).mean(axis=1)
        z=transform(x[tr.index],mp,ref);h=transform(x[query.index],mp,ref)
        role=mp.drop_duplicates("targetENSG").set_index("targetENSG").loc[z.index,"gene_role"]
        z=z.loc[role.eq("evaluate")];h=h.loc[z.index]
        g=tr.reset_index().pivot(index="donor",columns="arm",values="gsm")
        sig={a:z[g[a]].to_numpy()-z[g.Vehicle].to_numpy() for a in ["IL13","IL17"]}
        pooled={a:v.mean(axis=1) for a,v in sig.items()}
        for unit,grp in query.groupby("donor"):
            idx=grp.reset_index().set_index("arm").gsm;mask=train.loc[g.index,"asthma"].eq(grp.asthma.iloc[0]).to_numpy()
            matched={a:(v[:,mask].mean(axis=1) if mask.sum()>=5 else pooled[a]) for a,v in sig.items()}
            options={"pooled":pooled,"matched":matched,"half":{a:(pooled[a]+matched[a])/2 for a in sig}}
            for scheme in scheme_list:
                e=np.stack([-options[scheme][a]-(h[idx[b]]-h[idx.Combined]).values for a,b in [("IL13","IL17"),("IL17","IL13")]])
                rows.append(dict(split=label,fold=fold,donor=unit,scheme=scheme,mse=np.mean(e**2),mae=np.mean(abs(e)),n_eval=len(z),n_matching=mask.sum()))
    for fold in range(1,6):
        validation=train.index[train.fold==fold]
        score(train.index[train.fold!=fold],m[m.donor.isin(validation)],["pooled","matched","half"],"training_CV",fold)
    # One historical replay, using the submission's preselected rule.
    score(train.index,m[m.split=="holdout"],["pooled"],"historical_replay",0)
    return pd.DataFrame(rows)

