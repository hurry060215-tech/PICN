"""Query-level adapter. H is an open-candidate mask, not a tissue ligand assay."""
from freeze import P,W,R,read,save
import sys,json
import numpy as np
import pandas as pd
sys.path.insert(0,str(W/'picn_v20/core_algorithm'))
import picn_core
from picn_core import _linear

def dictionary():
    src=W/'response_release_20261204/results/GSE123603'
    split=read(src/'split.tsv',index_col=0);raw=read(src/'training_counts.tsv.gz',index_col=0)
    raw.index=raw.index.astype(str)
    roles=read(P/'data/gene_split.tsv',dtype={'gene_id':str}).set_index('gene_id').role
    anchor=roles[roles=='inference'].index
    valid=raw.loc[anchor].gt(0).all(axis=1)
    ref=np.exp(np.log(raw.loc[anchor[valid]]).mean(axis=1))
    sf=raw.loc[ref.index].div(ref,axis=0).median();center=np.exp(np.log(sf).mean())
    y=np.log2(1+raw.loc[roles.index].div(sf/center))
    groups=split.loc[y.columns].groupby('group').groups
    base=y[groups['untreated']].mean(axis=1)
    Q=pd.DataFrame({k:y[groups[k]].mean(axis=1)-base for k in ['IL4','IL6']})
    # Use the public dictionary contract without asserting receptor measurements or tissue eligibility.
    catalog=read(W/"picn_v20/response_dictionary/catalog.tsv").set_index("profile_id",drop=False)
    profiles=[]
    for ligand in Q:
        meta=catalog.loc["GSE123603."+ligand].to_dict()
        meta["quantification_method"]="training means; inference-anchor median ratio"
        raw_profile=pd.DataFrame(dict(gene_id=Q.index,Q1=Q[ligand].values,fit_state="DESCRIPTIVE_SUMMARY"))
        profiles.append((meta,raw_profile))
    structured=picn_core.prepare_response_dictionary(profiles)
    assert structured.Q0.isna().all() and structured.QR.isna().all()
    Q=structured.pivot(index="gene_id",columns="ligand",values="Q1").loc[Q.index,list(Q)]
    return Q,base,roles,ref,center,sf/center

def inverse(Q,observed,roles,query,out,context):
    assert Q.index.equals(observed.index) and Q.index.is_unique
    assert np.isfinite(Q).all().all() and np.isfinite(observed).all()
    roles=roles.loc[Q.index];inf=Q.loc[roles=='inference'];ev=Q.loc[roles=='evaluation']
    h=np.ones((1,Q.shape[1]));u=np.ones((1,1))
    D=_linear.dictionary(inf.to_numpy(),h)
    y=observed.loc[inf.index].to_numpy()
    # B is 1x0. T and its residual-space basis are the scalar identity. No whitening.
    design=dict(status='READY',D=D,y=y,yr=y[None,:],hr=h,q=inf.to_numpy(),u=u,axis='Q1',
        comparison_id=query,comparison_rows=[query],genes=inf.index.tolist(),excluded_genes=[],
        edges=list(Q),matches=[dict(edge=k,role='open_signature',scope=context,reasons=[]) for k in Q],
        h_evidence={k:dict(value=1,source='fixed open candidate set',unit='dimensionless',role='candidate mask') for k in Q},
        noise_mode='unknown',raw_scale=np.linalg.norm(D,2))
    geom=picn_core.assess_identifiability(design);fit=picn_core.fit_multi_lr_model(design)
    fit.update(estimand_class='response_coefficient',report_scope='FIXED_DICTIONARY_QUERY',
               coefficient_uncertainty='conditional on fixed dictionary; noise covariance unknown; SE unavailable')
    picn_core.generate_attribution_report(fit,out/'core'/query)
    a=np.array([next(o['estimate'] for o in fit['functions'] if o['name']==k) for k in Q])
    # Only identified evaluation row functions may be reported.
    rows=ev.to_numpy();null=geom['null']
    identifiable=np.linalg.norm(rows@null,axis=1)<=1e-10*np.linalg.norm(rows,axis=1)
    if geom['rank']!=Q.shape[1] or not identifiable.all():raise ValueError('Individual coefficients or predictions require a coarser report')
    ls=np.linalg.lstsq(D,y,rcond=None)[0];np.testing.assert_allclose(a,ls,rtol=1e-10,atol=1e-10)
    pred=pd.DataFrame({'observed':observed.loc[ev.index],'zero':0.,'IL4_only':ev.IL4,'IL6_only':ev.IL6,'Additive':ev.sum(axis=1),'PICN':rows@a},index=ev.index)
    scores=[]
    for model in ['zero','IL4_only','IL6_only','Additive','PICN']:
        err=pred.observed-pred[model];pred[model+'_residual']=err
        scores.append(dict(query=query,scope=context,model=model,n_eval=len(ev),RMSE=np.sqrt(np.mean(err**2)),MAE=err.abs().mean(),mean_residual=err.mean()))
    pred.insert(0,'query',query);pred.index.name='gene_id'
    summary=dict(query=query,scope=context,IL4_response_coefficient=a[0],IL6_response_coefficient=a[1],
                 D_rank=geom['rank'],s1=geom['singular'][0],s2=geom['singular'][1],D_condition=geom['condition_number'],
                 H_rank=1,n_inference=len(inf),n_evaluation=len(ev),identifiable_evaluation_rows=int(identifiable.sum()),
                 estimable_functions='both coefficients and all linear combinations',SE='UNKNOWN',max_OLS_difference=max(abs(a-ls)))
    return summary,scores,pred.reset_index()

def main():
    out=R/'response_decomposition';Q,base,roles,ref,center,sf=dictionary()
    save(Q.assign(vehicle=base,role=roles),out/'training_dictionary.tsv.gz',True);save(ref.rename('geomean'),out/'normalization_anchors.tsv.gz',True)
    src=W/'response_release_20261204/results/GSE123603';test=read(src/'locked_test_counts.tsv.gz',index_col=0);test.index=test.index.astype(str)
    split=read(src/'split.tsv',index_col=0);assert test.columns.equals(split.query("split=='locked_test'").index) and not set(test)&set(sf.index)
    sizes=test.loc[ref.index].div(ref,axis=0).replace(0,np.nan).median()/center
    obs=np.log2(1+test.loc[Q.index].div(sizes)).sub(base,axis=0)
    coefficients=[];scores=[];genes=[]
    for gsm,y in obs.items():
        c,s,g=inverse(Q,y,roles,gsm,out,'GSE123603 development combination')
        coefficients.append(c);scores+=s;genes.append(g)
    save(pd.DataFrame(coefficients),out/'coefficients_and_geometry.tsv')
    save(pd.DataFrame(scores),out/'evaluation_scores.tsv');save(pd.concat(genes),out/'evaluation_genes.tsv.gz')
    save(pd.concat([sf,sizes]).rename('size_factor'),out/'size_factors.tsv',True)
    print(pd.DataFrame(scores).groupby('model')[['RMSE','MAE']].mean())
if __name__=='__main__':main()


