"""Train-only donor folds and one post-selection replay on the historical 22."""
from pathlib import Path
import hashlib, importlib.util, sys, json
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
W=P.parents[1]
T=W/'picn_targeted_validation'
sys.path.insert(0,str(T/'overlay'))
spec=importlib.util.spec_from_file_location('original_measurement',T/'scripts/experiment.py')
ex=importlib.util.module_from_spec(spec);spec.loader.exec_module(ex)

def save(t,n):
    t.to_csv(P/n,sep='\t',index=False,float_format='%.15g')
def interval(v,level=.95):
    v=np.asarray(v)
    rng=np.random.default_rng(20261209)
    b=np.mean(rng.choice(v,(10000,len(v)),replace=True),axis=1)
    return np.quantile(b,[(1-level)/2,(1+level)/2])

def main():
    m=ex.M.copy();md=m.reset_index().drop_duplicates('donor').set_index('donor')
    assert (m.groupby('donor').asthma.nunique()==1).all()
    tr=md.loc[md.split.eq('train')].copy()
    tr['fold']=0
    for k,g in tr.groupby('asthma'):
        ids=sorted(g.index,key=lambda i:hashlib.sha256(('PICN-asthma-v1|'+i).encode()).hexdigest())
        tr.loc[ids,'fold']=np.arange(len(ids))%5+1
    save(tr.reset_index()[['donor','asthma','fold']],'context_folds.tsv')
    annotation=pd.read_csv(T/'data/annotation_split.tsv.gz',sep='\t').set_index('probeID')
    train=m[m.split.eq('train')]
    x,det=ex.read_part(train,True)
    rows=[];meta=[]
    def fold_run(ids,query,stage,fold,schemes,xx,holdx):
        t=m[m.donor.isin(ids)&m.arm.ne('Combined')]
        k=int(np.ceil(len(ids)*.5))
        keep=np.logical_or.reduce([(det[g.index]<.01).sum(axis=1)>=k for _,g in t.groupby('arm')])
        mp=annotation.loc[annotation.index.intersection(det.index[keep])]
        anchor=mp.index[mp.gene_role.eq('infer')]
        ref=np.sort(xx.loc[anchor,t.index].to_numpy(),axis=0).mean(axis=1)
        z=ex.transform(xx[t.index],mp,ref)
        h=ex.transform(holdx[query.index],mp,ref)
        erole=mp.drop_duplicates('targetENSG').set_index('targetENSG').loc[z.index,'gene_role']
        z=z.loc[erole.eq('evaluate')];h=h.loc[z.index]
        d=t.reset_index().pivot(index='donor',columns='arm',values='gsm')
        signals={arm:z[d[arm]].to_numpy()-z[d.Vehicle].to_numpy() for arm in ['IL13','IL17']}
        labels=md.loc[d.index,'asthma'].to_numpy()
        qmod={a:v.mean(axis=1) for a,v in signals.items()}
        for u,g in query.groupby('donor'):
            key=g.reset_index().set_index('arm').gsm
            mask=labels==md.loc[u,'asthma']
            specific={a:v[:,mask].mean(axis=1) if mask.sum()>=5 else qmod[a] for a,v in signals.items()}
            preds={'pooled':qmod,'matched':specific,'half':{a:(qmod[a]+specific[a])/2 for a in qmod}}
            for method in schemes:
                residual=np.stack([-preds[method][off]-(h[key[left]]-h[key.Combined]).values
                                    for off,left in [('IL13','IL17'),('IL17','IL13')]])
                rows.append(dict(split=stage,fold=fold,donor=u,asthma=md.loc[u,'asthma'],scheme=method,
                    mse=(residual**2).mean(),mae=np.abs(residual).mean(),n_eval=len(z),n_matching=int(mask.sum())))
        meta.append(dict(split=stage,fold=fold,n_train=len(t.donor.unique()),n_eval=len(z),detected_per_arm=k,n_probes=len(mp),n_anchors=len(anchor)))
    for f in range(1,6):
        a=tr.index[tr.fold.ne(f)]; hold=tr.index[tr.fold.eq(f)]
        fold_run(a,m[m.donor.isin(hold)],'training_CV',f,['pooled','matched','half'],x,x)
    cv=pd.DataFrame(rows)
    wide=cv.pivot(index='donor',columns='scheme',values='mse')
    out=[];passed=[]
    for method in ['matched','half']:
        diff=wide[method]-wide.pooled;lo,hi=interval(diff,.975)
        out.append(dict(scheme=method,paired_mean=diff.mean(),lower=lo,upper=hi,n=len(diff)))
        if hi<0:passed.append(method)
    selected=min(passed,key=lambda s:wide[s].mean()) if passed else 'pooled'
    save(pd.DataFrame(out),'context_selection.tsv')
    (P/'context_freeze.json').write_text(json.dumps({'selected':selected,'unit':'donor','primary_task':'A_fixed_omission','comparison':'pooled','n_train':len(tr),'protocol_sha256':hashlib.sha256((P/'protocol.md').read_bytes()).hexdigest(),'folds_sha256':hashlib.sha256((P/'context_folds.tsv').read_bytes()).hexdigest()},indent=2))
    hold=m[m.split.eq('holdout')]
    holdx,_=ex.read_part(hold)
    fold_run(tr.index,hold,'historical_replay',0,list(dict.fromkeys(['pooled',selected])),x,holdx)
    data=pd.DataFrame(rows);save(data,'context_units.tsv');save(pd.DataFrame(meta),'context_preprocessing.tsv')
    legacy=pd.read_csv(W/'picn_increment_audit_20261209/units/ASMC_all.tsv.gz',sep='\t',dtype={'donor':str})
    legacy=legacy.query("Q == 'true' and model == 'fixed' and endpoint == 'paired_change'").groupby('donor').MSE.mean()
    replay=data.query("split=='historical_replay' and scheme=='pooled'").set_index('donor').mse
    np.testing.assert_allclose(replay.loc[legacy.index],legacy,rtol=0,atol=1e-12)
    print(data.groupby(['split','scheme']).mse.agg(['mean','size']).to_string(),out,selected)
if __name__=='__main__':main()

