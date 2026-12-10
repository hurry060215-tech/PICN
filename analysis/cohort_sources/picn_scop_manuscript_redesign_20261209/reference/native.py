"""Authors' CytoSig native z-score ranking (default 43 cytokines)."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
P=Path(__file__).resolve().parent
sys.path[:0]=[str(P/'vendor'),str(P/'vendor/CytoSig-master')]
import CytoSig
W=P.parents[1]
Q=pd.read_csv(P/'vendor/CytoSig-master/CytoSig/signature.centroid',sep='\t',index_col=0)
Y=pd.read_csv(P/'native_inference_only.tsv.gz',sep='\t',index_col=0)
assert Y.index.is_unique
_,_,z,_=CytoSig.ridge_significance_test(Q,Y,alpha=1e4,alternative='two-sided',nrand=1000,cnt_thres=10,flag_normalize=True,verbose=False)
assert np.isfinite(z).all().all()
z.to_csv(P/'native_cytosig_z.tsv',sep='\t')
out=[]
for col in z:
    label,donor=col.split('_');rank=z[col].rank(ascending=False,method='average')[label]
    out.append(dict(dataset='GSE146374',unit=donor,target=label,method='CytoSig',candidates=len(z),rank=rank,top1=int(rank==1),n_infer=len(Q.index.intersection(Y.index))))
pd.DataFrame(out).to_csv(P/'native_cytosig_units.tsv',sep='\t',index=False)
print(pd.DataFrame(out).groupby('target')[['top1','rank']].mean())

