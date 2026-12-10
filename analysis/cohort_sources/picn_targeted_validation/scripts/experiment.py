"""Three ordered phases. No held-out A/B expression is selected until score()."""
from pathlib import Path
import sys,json,gzip,datetime,itertools,hashlib
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parents[1]; O=P/'results'; DATA=P/'data'
sys.path.insert(0,str(P/'overlay'))
import picn_core as pc
from picn_core import _linear
M=pd.read_csv(DATA/'split.tsv',sep='\t',dtype={'donor':str}).set_index('gsm')
MODELS=['zero_change','fixed_additive','scaled_additive','scaled_A','scaled_B','two_OLS']
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4<<20),b''):h.update(b)
    return h.hexdigest()
def lock(path,files):
    obj={p.relative_to(P).as_posix():sha(p) for p in files}
    path.write_text(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=obj),indent=2))
def check(path):
    for k,v in json.loads(path.read_text(encoding='utf8'))['files'].items():assert sha(P/k)==v,k
def save(x,p,index=False):x.to_csv(p,sep='\t',index=index,na_rep='NA')
def read_part(meta,detect=False):
    assert meta.index.is_unique and meta.well.is_unique
    path=DATA/'GSE146374_raw.csv.gz'
    head=pd.read_csv(path,nrows=0).columns
    names={w+'.AVG_Signal':g for g,w in meta.well.items()}
    ps={w+'.Detection Pval':g for g,w in meta.well.items()} if detect else {}
    z=pd.read_csv(path,usecols=[head[0],*names,*ps],low_memory=False).set_index(head[0],verify_integrity=True)
    signal=z[list(names)].rename(columns=names)
    if not np.isfinite(signal.to_numpy()).all():raise ValueError('nonfinite raw intensity')
    return np.log2(signal.clip(lower=1)),(z[list(ps)].rename(columns=ps) if detect else None)
def transform(z,mp,ref):
    x=z.loc[mp.index];anchor=mp.gene_role.eq('infer')
    def project(v):
        levels,counts=np.unique(v[anchor],return_counts=True)
        target=np.add.reduceat(ref,np.r_[0,counts.cumsum()[:-1]])/counts
        return np.interp(v,levels,target)
    return pd.DataFrame({k:project(v) for k,v in x.items()},index=x.index).groupby(mp.targetENSG).median()
def prepare():
    check(P/'logs/design_lock.json')
    train=M[M.role=='training'];assert set(train.arm)=={'Vehicle','IL13','IL17'} and train.donor.nunique()==45
    x,det=read_part(train,True);mp=pd.read_csv(DATA/'annotation_split.tsv.gz',sep='\t').set_index('probeID')
    good=np.logical_or.reduce([(det[list(group.index)]<.01).sum(axis=1)>=23 for _,group in train.groupby('arm')])
    mp=mp.loc[mp.index.intersection(x.index[good])]
    ref=np.sort(x.loc[mp.index[mp.gene_role=='infer']].to_numpy(),axis=0).mean(axis=1)
    z=transform(x,mp,ref)
    def group(arm):
        rows=train[train.arm==arm].set_index('donor',append=True)
        g=z[rows.index.get_level_values('gsm')].copy();g.columns=rows.index.get_level_values('donor')
        return g.sort_index(axis=1)
    v=group('Vehicle');Q=pd.DataFrame({k:(group(arm)-v).mean(axis=1) for k,arm in [('A','IL13'),('B','IL17')]})
    Q['role']=mp.drop_duplicates('targetENSG').set_index('targetENSG').loc[Q.index,'gene_role']
    assert Q.notna().all().all()
    save(Q,O/'frozen_dictionary.tsv.gz',True);save(mp,DATA/'retained_probes.tsv.gz',True)
    save(Q[['role']],DATA/'gene_split.tsv',True);np.save(DATA/'reference.npy',ref)
    lock(P/'logs/gene_lock.json',[O/'frozen_dictionary.tsv.gz',DATA/'gene_split.tsv',DATA/'retained_probes.tsv.gz',DATA/'reference.npy',P/'scripts/experiment.py',P/'validation_protocol.md',DATA/'split.tsv'])
def load():
    check(P/'logs/gene_lock.json')
    return (pd.read_csv(O/'frozen_dictionary.tsv.gz',sep='\t',index_col=0),pd.read_csv(DATA/'retained_probes.tsv.gz',sep='\t',index_col=0),np.load(DATA/'reference.npy'))
def linearfit(q,y,donor):
    D=_linear.dictionary(q.values,np.ones((1,2)))
    design=dict(status='READY',edges=['A','B'],axis='Q1',comparison_id=donor,comparison_rows=[donor],matches=[],
                h_evidence={'meaning':'open external stimulus candidates, no sender attribution'},q=q.values,hr=np.ones((1,2)),
                yr=y.values[None,:],u=np.eye(1),D=D,y=y.values,genes=q.index.tolist(),excluded_genes=[],noise_mode='unknown',raw_scale=np.linalg.norm(D,2))
    fit=pc.fit_multi_lr_model(design);geo=fit['geometry'];assert geo['rank']==2
    a=np.array([f['estimate'] for f in fit['functions']])
    oracle=np.linalg.lstsq(D,y,rcond=None)[0];np.testing.assert_allclose(a,oracle,rtol=0,atol=1e-10)
    return a,geo,float(max(abs(a-oracle)))
def predict():
    Q,mp,ref=load();query=M[M.role=='query_input'];assert set(query.arm)=={'Combined','Vehicle'}
    x,_=read_part(query);z=transform(x,mp,ref).loc[Q.index]
    inf=Q.role=='infer';q=Q.loc[inf,['A','B']];F=Q.loc[~inf,['A','B']]
    preds=[];coeff=[]
    cat=pd.DataFrame(dict(sender='external_stimulus',receiver='ASMC',ligand=['IL13','IL17'],receptor='UNKNOWN',
                    ligand_parts=['IL13','IL17'],receptor_parts='',profile_id=['ASMC.IL13','ASMC.IL17'],missing_reason=''),index=F.columns)
    for donor,units in query.groupby('donor'):
        ids=units.reset_index().set_index('arm').gsm
        y=z.loc[q.index,ids.Combined]-z.loc[q.index,ids.Vehicle]
        a,geo,err=linearfit(q,y,donor);combined=F.values@a
        ab=q.A+q.B;c=ab@y/(ab@ab);a1=q.A@y/(q.A@q.A);b1=q.B@y/(q.B@q.B)
        params={'zero_change':a,'fixed_additive':np.ones(2),'scaled_additive':np.array([c,c]),
                'scaled_A':np.array([a1,0]),'scaled_B':np.array([0,b1]),'two_OLS':a}
        h=pd.DataFrame([[1.,1.]],index=[donor],columns=F.columns);t=pd.DataFrame([[1.]],index=[donor],columns=[donor])
        for model,theta in params.items():
            fm=pc.FrozenModel(model,h,t,F,pd.Series(theta,index=F.columns),pd.DataFrame(index=F.columns),
                pd.DataFrame(0.,index=t.index,columns=F.index),pd.DataFrame({'condition':['AB query']},index=[donor]),cat,
                'parallel stimulus omission','prespecified response coefficients')
            coeff.append(dict(donor=donor,model=model,coef_A=theta[0],coef_B=theta[1],rank_D=geo['rank'],s1=geo['singular'][0],s2=geo['singular'][1],OLS_max_error=err))
            for off in ['A','B']:
                v=pc.virtual_intervention(fm,kind='edge',target=off,strength=float(model!='zero_change'))
                delta=v['delta_response'].values[0]
                preds.append(pd.DataFrame(dict(donor=donor,off=off,model=model,gene=F.index,pred_delta=delta,
                    pred_post=v['perturbed_prediction'].values[0],common_anchor_post=combined+delta)))
    save(pd.concat(preds,ignore_index=True),O/'locked_predictions.tsv.gz')
    save(pd.DataFrame(coeff),O/'coefficients.tsv')
    lock(P/'logs/prediction_lock.json',[O/'locked_predictions.tsv.gz',O/'coefficients.tsv',P/'logs/gene_lock.json'])
def score():
    check(P/'logs/prediction_lock.json');Q,mp,ref=load()
    test=M[M.split=='holdout'];x,_=read_part(test);ev=Q.index[Q.role=='evaluate']
    z=transform(x,mp,ref).loc[ev];truth=[]
    for donor,units in test.groupby('donor'):
        ids=units.reset_index().set_index('arm').gsm
        for off,end in [('B','IL13'),('A','IL17')]:
            truth.append(pd.DataFrame(dict(donor=donor,off=off,gene=ev,truth_delta=z[ids[end]].values-z[ids.Combined].values,
                truth_post=z[ids[end]].values-z[ids.Vehicle].values,endpoint_gsm=ids[end],combination_gsm=ids.Combined,vehicle_gsm=ids.Vehicle)))
    obs=pd.concat(truth,ignore_index=True);save(obs,O/'observed_endpoints.tsv.gz')
    pred=pd.read_csv(O/'locked_predictions.tsv.gz',sep='\t',dtype={'donor':str})
    d=pred.merge(obs,on=['donor','off','gene'],validate='many_to_one');assert len(d)==len(pred)==22*2*6*len(ev)
    rows=[]
    for (unit,off,model),g in d.groupby(['donor','off','model']):
        r=dict(donor=unit,off=off,model=model,n_eval=len(g))
        for label,field,truthfield in [('delta','pred_delta','truth_delta'),('post','pred_post','truth_post'),('post_common','common_anchor_post','truth_post')]:
            err=g[field]-g[truthfield];r[label+'_MSE']=(err**2).mean();r[label+'_MAE']=err.abs().mean()
        rows.append(r)
    metrics=pd.DataFrame(rows);save(metrics,O/'per_unit_direction.tsv')
    cols=[s for s in metrics if s.endswith(('_MSE','_MAE'))]
    unit=metrics.groupby(['donor','model'],as_index=False)[cols].mean()
    save(unit,O/'per_unit.tsv');save(unit.groupby('model')[cols].mean(),O/'mean_by_unit.tsv',True)
    save(metrics.groupby(['off','model'])[cols].mean(),O/'mean_by_direction.tsv',True)
    dif=[]
    pool=pd.concat([metrics,unit.assign(off='mean_within_donor')])
    for (unit_id,off),g in pool.groupby(['donor','off']):
        g=g.set_index('model')
        for i,j in itertools.combinations(MODELS,2):
            dif.append(dict(donor=unit_id,off=off,left=i,right=j,**{s+'_left_minus_right':g.at[i,s]-g.at[j,s] for s in cols}))
    save(pd.DataFrame(dif),O/'paired_errors.tsv');print('units',len(unit.donor.unique()),'evaluation genes',len(ev));print(unit.groupby('model')[cols].mean())
if __name__=='__main__':{'prepare':prepare,'predict':predict,'score':score}[sys.argv[1]]()

