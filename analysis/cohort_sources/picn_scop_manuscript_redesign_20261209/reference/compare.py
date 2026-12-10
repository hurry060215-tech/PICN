"""Reference swaps for query-conditioned OLS on identical keys within a cohort."""
from pathlib import Path
import sys,json,re
import numpy as np
import pandas as pd
import context
P=context.P;W=context.W;T=context.T;ex=context.ex
I=W/'picn_four_figure_run_20261209/level1/original_inputs'
ROOT=W/'picn_v20_validation/results'
read=lambda file,**kwargs:pd.read_csv(file,sep='\t',**kwargs)
save=context.save
cols=['IL13','IL17A','IL4','IL6']
def references():
    meta=read(I/'diff.merge.info',index_col=0)
    meta=meta.loc[meta.Treatment.isin(cols)].copy()
    meta['study']=meta.index.to_series().str.extract(r'(GSE[0-9]+)',expand=False)
    blacklist={'GSE146374','GSE123603','GSE46903',*pd.read_csv(W/'picn_v20/response_dictionary/catalog.tsv',sep='\t').experiment_id.astype(str)}
    meta=meta[meta.study.notna() & ~meta.study.isin(blacklist)].copy()
    meta['fibroblast']=meta.Condition.str.fullmatch('Fibroblast',case=False).fillna(False)
    save(meta.rename_axis('contrast').reset_index(),'reference_sources_screened.tsv')
    overlap=read(P/'source_overlap.tsv')
    trusted=overlap.groupby('candidate').eligible_proxy.all()
    meta=meta[meta.study.isin(trusted.index[trusted])].copy()
    with __import__('gzip').open(P/'diff.merge.gz','rt') as f: head=f.readline().rstrip('\n').split('\t')
    # CytoSig's wide text header omits the first (gene-symbol) field.
    names=['symbol',*head]
    selected=set(meta.index); assert selected<=set(head)
    matrix=pd.read_csv(P/'diff.merge.gz',sep='\t',skiprows=1,names=names,usecols=['symbol',*selected],index_col='symbol').replace([np.inf,-np.inf],np.nan)
    assert matrix.index.is_unique and len(matrix)>1000
    dictionaries={}
    for label,t in [('study_pool',meta),('fibroblast',meta[meta.fibroblast])]:
        groups={l:{} for l in cols}
        for (l,s),g in t.groupby(['Treatment','study']):
            groups[l][s]=matrix[g.index].mean(axis=1)
        dictionaries[label]=pd.DataFrame({l:pd.DataFrame(grp).mean(axis=1) for l,grp in groups.items()})
    save(meta.rename_axis('contrast').reset_index(),'reference_sources.tsv')
    return dictionaries
def one_to_one(mapping,key,sym):
    pairs=mapping[[key,sym]].dropna().drop_duplicates()
    pairs=pairs[~pairs.duplicated(key,False)&~pairs.duplicated(sym,False)]
    return pairs.set_index(key)[sym]
def asmc():
    q,mp,ref=ex.load()
    hold=ex.M[ex.M.split.eq('holdout')]
    z=ex.transform(ex.read_part(hold)[0],mp,ref).loc[q.index]
    mp=read(T/'data/probe_mapping.tsv',dtype=str); sm=one_to_one(mp,'targetENSG','targetHGNC')
    by=hold.reset_index().pivot(index='donor',columns='arm',values='gsm')
    return q[['A','B']].set_axis(cols[:2],axis=1),q.role.eq('infer'),sm,by,z
def common_refs(own,role,mapper,refs):
    D={'matched':own.copy()}
    for name,reference in refs.items():
        # Missing an entire candidate makes that reference unavailable for this task.
        if reference[own.columns].isna().all(axis=0).any():continue
        key=mapper.reindex(own.index)
        mat=reference[own.columns].reindex(key).set_axis(own.index)
        D[name]=mat
    common=own.index[np.logical_and.reduce([np.isfinite(mat).all(axis=1) for mat in D.values()])]
    if not role.loc[common].any() or role.loc[common].all():raise ValueError('No shared inference/evaluation genes')
    return {k:v.loc[common] for k,v in D.items()},role.loc[common]
def score(rows,ds,task,u,name,inf,pred,truth):
    err=np.asarray(pred)-np.asarray(truth)
    rows.append(dict(dataset=ds,endpoint=task,unit=u,reference=name,mse=np.mean(err**2),mae=np.abs(err).mean(),n_infer=int(inf.sum()),n_eval=int((~inf).sum())))
def others(ds,nm,p,own,refs,mapper,role,rows,tag):
    qset,ir=common_refs(own,role,mapper,refs)
    ev=read(p/('inverse_predictions.tsv.gz' if ds=='GSE46903' else 'evaluation_genes.tsv.gz'),dtype={'gene_id':str})
    dd=read(p/'inverse_coefficients.tsv').set_index('query').donor if ds=='GSE46903' else None
    for di in (p/'core').iterdir():
        query=di.name
        if tag and not query.endswith(tag):continue
        geo=json.loads((di/'attribution.json').read_text());v=np.load(di/'vectors.npz')
        inf=pd.Series((v['residual']+v['fitted']).ravel(),index=pd.Index(geo['genes']).astype(str))
        target=ev[ev['query'].eq(query)].set_index('gene_id').observed
        for name,mat in qset.items():
            A,F=mat[ir],mat[~ir]
            beta=np.linalg.lstsq(A.to_numpy(),inf.loc[A.index],rcond=None)[0]
            score(rows,ds,nm,dd[query] if dd is not None else query,name,ir,F@beta,target.loc[F.index])
def main():
    refs=references();q,ir,mp,by,z=asmc()
    native=pd.DataFrame({a+'_'+d:z.loc[q.index[ir],by.at[d,arm]]-z.loc[q.index[ir],by.at[d,'Vehicle']] for a,arm in [('IL13','IL13'),('IL17A','IL17')] for d in by.index}).rename(index=mp)
    native=native.loc[native.index.isin(mp)]
    native.to_csv(P/'native_inference_only.tsv.gz',sep='\t',index_label='symbol')
    qset,ir=common_refs(q,ir,mp,refs);rows=[]
    for name,m in qset.items():
        A,F=m[ir],m[~ir]
        for u,g in by.iterrows():
            qi=z.loc[A.index,g.Combined]-z.loc[A.index,g.Vehicle]
            beta=np.linalg.lstsq(A.to_numpy(),qi,rcond=None)[0]
            comb=z.loc[F.index,g.Combined]
            om=[-F.iloc[:,j]*beta[j]-(z.loc[F.index,g[left]]-comb) for j,left in enumerate(['IL17','IL13'])]
            score(rows,'GSE146374','conditional_omission',u,name,ir,np.stack(om),0)
            score(rows,'GSE146374','combined_response',u,name,ir,F@beta,comb-z.loc[F.index,g.Vehicle])
    p=ROOT/'response_decomposition';base=read(p/'training_dictionary.tsv.gz',dtype={'gene_id':str}).set_index('gene_id')
    entrez=one_to_one(read(I/'entrez_symbol.tsv',dtype=str),'ENTREZID','SYMBOL')
    for ds,task,path,tag in [('GSE123603','combined_response',p,None),('GSE46903','paired_IL4',ROOT/'external_validation','_paired_single_full'),('GSE46903','IL4_increment',ROOT/'external_validation','_paired_combo_increment')]:
        roles=base.role if ds=='GSE123603' else read(path/'external_gene_roles.tsv',dtype={'gene_id':str}).set_index('gene_id').role
        others(ds,task,path,base.loc[roles.index,['IL4','IL6']],refs,entrez,roles.isin(['inference','infer']),rows,tag)
    t=pd.DataFrame(rows);save(t,'reference_units.tsv')
    summ=[]
    for (ds,ep),g in t.groupby(['dataset','endpoint']):
        tab=g.pivot(index='unit',columns='reference',values='mse')
        for ref in tab:
            diff=tab[ref]-tab.matched
            lo,hi=context.interval(diff) if ds in ('GSE146374','GSE46903') else (np.nan,np.nan)
            summ.append(dict(dataset=ds,endpoint=ep,reference=ref,mean_mse=tab[ref].mean(),paired_diff=diff.mean(),lo=lo,hi=hi,n=len(diff),n_infer=g.n_infer.iloc[0],n_eval=g.n_eval.iloc[0]))
    save(pd.DataFrame(summ),'reference_summary.tsv')
    print(pd.DataFrame(summ).to_string(index=False))
if __name__=='__main__':main()

