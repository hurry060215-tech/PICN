import hashlib, json
import numpy as np
import pandas as pd
from paths import DATA_ROOT
P=DATA_ROOT/'picn_targeted_validation'
O=P/'results'
DATA=P/'data'
M=pd.read_csv(DATA/'split.tsv',sep='\t',dtype={'donor':str}).set_index('gsm')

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

def load():
    check(P/'logs/gene_lock.json')
    return (pd.read_csv(O/'frozen_dictionary.tsv.gz',sep='\t',index_col=0),pd.read_csv(DATA/'retained_probes.tsv.gz',sep='\t',index_col=0),np.load(DATA/'reference.npy'))

def transform(z,mp,ref):
    x=z.loc[mp.index];anchor=mp.gene_role.eq('infer')
    def project(v):
        levels,counts=np.unique(v[anchor],return_counts=True)
        target=np.add.reduceat(ref,np.r_[0,counts.cumsum()[:-1]])/counts
        return np.interp(v,levels,target)
    return pd.DataFrame({k:project(v) for k,v in x.items()},index=x.index).groupby(mp.targetENSG).median()

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4<<20),b''):h.update(b)
    return h.hexdigest()
def check(path):
    for k,v in json.loads(path.read_text(encoding='utf8'))['files'].items():assert sha(P/k)==v,k
