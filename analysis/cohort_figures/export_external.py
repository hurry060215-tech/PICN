"""Prepare per-library and per-gene transfer readouts on the registered gene intersection."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
def tsv(p,**kwargs):return pd.read_csv(p,sep="\t",**kwargs)
def g(n1,n2):return [f'GSM{x}' for x in range(n1,n2+1)]

def unique_symbol(df):
    df=df.copy();df=df.loc[df.index.notna()];df.index=df.index.astype(str).str.strip().str.upper()
    return df[~df.index.duplicated(False)&(df.index!='')&(df.index!='NAN')]

def qc_readout(mat,controls,treat):
    # Column-specific library abundance already normalized before transformation.
    l=np.log2(mat+1.);return l[treat].sub(l[controls].mean(axis=1),axis='index')

def counts_218732(D):
    cols=[]
    for f in sorted(D.glob('GSM*.txt.gz')):
        m=tsv(f,comment='#',usecols=[0,6]);m=m.set_index('Geneid').iloc[:,0]
        if not m.index.is_unique or m.min()<0 or not np.array_equal(np.floor(m),m):raise ValueError(f)
        cols.append(m.rename(f.name.split('_')[0]))
    mat=pd.concat(cols,axis=1)
    if mat.isna().any().any():raise ValueError('incompatible featureCounts rows')
    return unique_symbol(mat.div(mat.sum(),axis=1)*1e6)
def export(workspace, output):
    D=workspace/"picn_four_figure_run_20261209/application/inputs"
    S=D.parent/"source_data"
    new=counts_218732(D)
    cw=tsv(S/"geo_sample_manifest.tsv")
    f=tsv(D/"GSE109353_FPKM_Il33KO-MG-AS.txt.gz").dropna(subset=["Gene_ID"]).drop(columns="Ensembl_ID").set_index("Gene_ID")
    lookup=cw[cw.series=="GSE109353"].set_index("description").gsm.to_dict()
    foreign=unique_symbol(f).rename(columns=lookup)
    evalpred=tsv(S/'evaluation_gene_predictions.tsv.gz')
    a_ref=tsv(S/'external_complete_profiles.tsv.gz').set_index('symbol')
    rows=[];points=[];program_tests=[];full=[]
    # The signal used as the reference is distinct for each comparison.
    configs=[('AREG_drops','GSE218732','SAME_STUDY_ORTHOGONAL','AREG 10 ng/mL vs vehicle, fetal mouse AS droplets',new,g(6755831,6755833),g(6755834,6755836),'CD11b','AREG_Q1'),
             ('Il33_globalKO','GSE109353','INDEPENDENT_STUDY_CONTEXT_SHIFT','whole-animal Il33 KO vs WT, P12 spinal MG',foreign,g(2940316,2940318),g(2940313,2940315),'IL33',None),
             ('Il33_condKO','GSE218732','SAME_STUDY_RELATED_CONTRAST','AS conditional Il33 KO vs WT, sorted MG',new,g(6755843,6755846),g(6755847,6755850),'IL33',None),
             ('ST2_condKO','GSE218732','SAME_STUDY_RELATED_CONTRAST','MG ST2 KO vs WT, sorted MG',new,g(6755851,6755853),g(6755854,6755856),'ST2',None)]
    for name,series,role,contr,mat,ctl,treated,arm,rr in configs:
        genes=evalpred.loc[evalpred.arm==arm,'gene'].unique()
        genes=sorted(set(genes)&set(mat.index[mat[ctl].mean(axis=1)>=1]))
        ref=a_ref.AREG_Q1.reindex(genes) if rr else evalpred[evalpred.arm==arm].groupby('gene')['observed'].mean().reindex(genes)
        X=qc_readout(mat.loc[genes],ctl,ctl+treated)

        for gsm in treated:
            full.append(pd.DataFrame(dict(check=name,series=series,role=role,contrast=contr,gsm=gsm,gene=genes,
                reference_label='ICV AREG Q1' if rr else 'GSE200457 '+arm+' observed KO-control',
                observed=X[gsm].to_numpy(),ref=ref.to_numpy())))
    pd.concat(full,ignore_index=True).to_csv(output,sep="\t",index=False,compression={"method":"gzip","mtime":0})

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("workspace",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();export(a.workspace,a.output)
