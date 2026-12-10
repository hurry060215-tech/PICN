from inverse import *
def normalize(frame,training):
    # Each chip gets the same training target. Use average target values over raw-intensity ties.
    if not np.isfinite(frame.to_numpy()).all():raise ValueError('Nonfinite raw probe; review before scoring')
    z=np.log2(frame.clip(lower=1))
    target=np.sort(z[training].to_numpy(),axis=0).mean(axis=1)
    out={}
    for col,v in z.items():
        unique,inv,counts=np.unique(v,return_inverse=True,return_counts=True)
        start=np.r_[0,counts.cumsum()[:-1]]
        out[col]=(np.add.reduceat(target,start)/counts)[inv]
    return pd.DataFrame(out,index=z.index),target

def run(ds):
    out=R/'receptor_holdout'/ds;out.mkdir(exist_ok=True,parents=True)
    m=read(P/f'data/{ds}_folds.tsv').set_index('gsm')
    d=read(W/f'public_data_v13/cache/{ds}/{ds}_non-normalized.txt.gz')
    d=d.dropna(subset=['ID_REF']);d.ID_REF=d.ID_REF.str.strip()
    d=d.set_index('ID_REF',verify_integrity=True)
    mapping=read(W/f'public_data_v13/results/{ds}/probe_mapping.tsv.gz',dtype={'Entrez_Gene_ID':str}).set_index('ID_REF')
    mapping=mapping.Entrez_Gene_ID.reindex(d.index)
    raw=pd.DataFrame({k:d[v] for k,v in m.author_id.items()})
    det={}
    for k,name in m.author_id.items():
        j=d.columns.get_loc(name);assert d.columns[j+1].startswith('Detection Pval')
        det[k]=d.iloc[:,j+1]
    det=pd.DataFrame(det)
    metrics=[];genes=[];audits=[]
    for fold in (1,2,3):
        tr=m[m.fold!=fold];te=m[m.fold==fold]
        assert not set(te.unit)&set(tr.unit) and len(tr)==8 and len(te)==4
        z,target=normalize(raw,list(tr.index))
        keep=(det[tr.index].lt(.01).sum(axis=1)>=3)&mapping.str.fullmatch('[0-9]+',na=False)
        expr=z.loc[keep].groupby(mapping[keep]).mean();expr.index=expr.index.astype(str)
        folder=out/f'fold{fold}';folder.mkdir(exist_ok=True)
        save(pd.Series(target,name='training_quantile'),folder/'quantile_reference.tsv.gz')
        save(mapping[keep].rename('Entrez'),folder/'retained_probes.tsv.gz',True)
        f=picn_core.estimate_response(expr[tr.index],tr[['unit','x','r']],assay='log_array',block='unit',output=folder)
        f=f.set_index('gene_id').loc[expr.index]
        identity=float((f.Q1-f.Q0-f.QR).abs().max())
        cov_error=max(abs(f.cov_Q1_Q1-f.cov_Q0_Q0-2*f.cov_Q0_QR-f.cov_QR_QR).max(),
                      abs(f.cov_Q0_Q1-f.cov_Q0_Q0-f.cov_Q0_QR).max(),
                      abs(f.cov_Q1_QR-f.cov_Q0_QR-f.cov_QR_QR).max())
        assert identity<1e-10 and cov_error<1e-10
        units={}
        for name,r in [('WT',1),('KO',0)]:
            pair=te[te.r==r].set_index('x')
            assert len(pair)==2
            gsm=te[(te.r==r)&(te.x==1)].index.item();ctrl=te[(te.r==r)&(te.x==0)].index.item()
            units[name]=expr[gsm]-expr[ctrl]
        units['WT_minus_KO']=units['WT']-units['KO']
        X=np.column_stack([pd.get_dummies(tr.unit,dtype=float),tr.x,tr.x*tr.r])
        rank=np.linalg.matrix_rank(X)
        audits.append(dict(series=ds,fold=fold,training_libraries=len(tr),test_libraries=len(te),training_rank=rank,training_residual_df=len(tr)-rank,
                            n_genes=len(expr),max_effect_identity_error=identity,max_covariance_error=cov_error))
        for state,obs in units.items():
            common=f.Q1 if state!='WT_minus_KO' else f.Q1*0
            aware={'WT':f.Q1,'KO':f.Q0,'WT_minus_KO':f.QR}[state]
            tab=pd.DataFrame(dict(gene_id=expr.index,series=ds,fold=fold,state=state,observed=obs.values,zero=0.,common_Q1=common.values,state_aware=aware.values))
            for model in ('zero','common_Q1','state_aware'):
                resid=tab.observed-tab[model];tab[model+'_residual']=resid
                metrics.append(dict(series=ds,fold=fold,state=state,model=model,genes=len(tab),RMSE=np.sqrt(np.mean(resid**2)),MAE=resid.abs().mean(),mean_residual=resid.mean()))
            genes.append(tab)
    save(pd.concat(genes),out/'gene_predictions.tsv.gz');save(pd.DataFrame(metrics),out/'fold_scores.tsv');save(pd.DataFrame(audits),out/'fit_audit.tsv')
    print(ds,pd.DataFrame(metrics).groupby(['state','model']).RMSE.mean())
if __name__=='__main__':
    for ds in ['GSE96695','GSE96694']:run(ds)


