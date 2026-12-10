from pathlib import Path
import hashlib,re,json
import pandas as pd
import numpy as np
P=Path(__file__).resolve().parents[1];W=P.parent;R=P/'results'
def read(p,**k):return pd.read_csv(p,sep='\t',**k)
def save(t,p,index=False):t.to_csv(p,sep='\t',index=index,na_rep='NA')
def hashed(g):return hashlib.sha256(('PICN-validation-v1|'+str(g)).encode()).hexdigest()
def main():
    src=W/'response_release_20261204/results/GSE123603'
    m=read(src/'split.tsv',index_col=0);raw=read(src/'training_counts.tsv.gz',index_col=0)
    assert raw.columns.equals(m.query("split=='training'").index)
    groups=m.loc[raw.columns].groupby('group').groups
    keep=np.logical_or.reduce([((raw/raw.sum()*1e6)[ids]>1).sum(axis=1)>=2 for ids in groups.values()])
    g=pd.DataFrame({'gene_id':raw.index[keep].astype(str)});g['sha256']=g.gene_id.map(hashed)
    g['role']=np.where(g.sha256.str[:2].map(lambda s:int(s,16)%2)==0,'inference','evaluation')
    assert len(g)==14655 and g.gene_id.is_unique
    save(g,P/'data/gene_split.tsv')
    for ds in ['GSE96695','GSE96694']:
        d=read(W/f'public_data_v13/results/{ds}/samples.tsv');d['fold']=d.rep
        d['unit']=['r'+str(r)+'_culture'+str(j) for r,j in zip(d.r,d.rep)]
        assert (d.groupby(['unit','x']).size()==1).all() and d.unit.nunique()==6
        save(d,P/f'data/{ds}_folds.tsv')
    a=read(P/'data/GSE46903_all_metadata.tsv')
    kv=a.characteristics_ch1.apply(lambda s:dict(x.split(': ',1) for x in s.split(' | ') if ': ' in x)).apply(pd.Series)
    a=a.join(kv);a['chip_position']=a.title.str.extract(r'\[([^\]]+)\]$');a['chip']=a.chip_position.str.split('_').str[0]
    cols=['geo_accession','title','donor','initial differentiation','time','activation stimuli','platform_id','chip_position','chip','description']
    d=a[cols].rename(columns={'geo_accession':'gsm','initial differentiation':'background','activation stimuli':'condition'}).copy()
    save(d,P/'data/GSE46903_sample_map.tsv')
    assert d.loc[d.gsm=='GSM1140674','time'].item()=='0h'
    d=d[(d.background=='GM-CSF')&(d.time=='72h')&(d.description=='Macrophage')];ctl=d.loc[d.condition=='con','donor']
    assert len(ctl)==ctl.nunique()==7
    select=(d.donor.isin(ctl)&d.condition.isin(['con','IL4']))|(d.donor.isin(['BC66','BC67','BC68'])&d.condition.isin(['IL4','upLPS','IL4+upLPS']))|(d.donor.isin(['BC12','BC15','BC17'])&d.condition.isin(['TNFa','PGE2','P3C','TNFa+P3C','P3C+PGE2','TNFa+PGE2+P3C']))
    d=d[select].copy();assert d.gsm.nunique()==len(d)==41 and not d.duplicated(['donor','condition']).any()
    d['role']=np.select([d.condition.eq('con'),d.condition.isin(['IL4+upLPS','TNFa+PGE2+P3C']),d.donor.isin(ctl)&d.condition.eq('IL4')],['control_reference','real_combination_query','external_single_query'],default='measured_support')
    save(d,P/'data/GSE46903_locked.tsv')
    print(g.role.value_counts());print(d.groupby(['condition','role']).size())
if __name__=='__main__':main()

