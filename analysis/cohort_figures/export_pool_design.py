"""Maintainer export of the fixed 30-channel reference design from the prepared study workspace."""
from pathlib import Path
import argparse, ast, gzip
import numpy as np
import pandas as pd

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workspace",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    import sys
    w=args.workspace.resolve()
    sys.path.insert(0,str(w/"picn_increment_audit_20261209"))
    from asmc import get
    _,q,meta,z=get()
    n=w/"picn_nature_redesign_20261209"
    src=(n/"run_level2_and_cohorts.py").read_text(encoding="utf8")
    node=next(f for f in ast.parse(src).body if getattr(f,"name","")=="build_asmc_open_candidate_dictionary")
    env=dict(DATA_DIR=n/"data",W_ROOT=w,np=np,pd=pd,Path=Path)
    exec(ast.get_source_segment(src,node),env)
    mapping=pd.read_csv(w/"picn_targeted_validation/data/probe_mapping.tsv",sep="\t").dropna(subset=["targetENSG","targetHGNC"])
    e2s=mapping.drop_duplicates("targetENSG").set_index("targetENSG").targetHGNC.to_dict()
    s2e=mapping.drop_duplicates("targetHGNC").set_index("targetHGNC").targetENSG.to_dict()
    Q,role,_,_=env[node.name](q,z,meta[meta.split=="train"],e2s,s2e)
    cols=list(Q.columns);ii=role.eq("infer").to_numpy()
    pp=n/"data/nichenet_v2_lt.tsv.gz"
    with gzip.open(pp,"rt",encoding="utf8") as stream:hdr=stream.readline().rstrip("\n").split("\t")
    prior=pd.read_csv(pp,sep="\t",usecols=[hdr[0],*[k for k in cols if k in hdr]],index_col=0)
    sym=pd.Index([e2s.get(g,"") for g in Q.index])[ii]
    nn=np.full((len(sym),len(cols)),np.nan)
    for j,k in enumerate(cols):
        if k in prior.columns:
            v=prior[k].reindex(sym).fillna(0.).values
            nn[:,j]=(v-v.mean())/(v.std() if v.std()>1e-12 else 1.)
    np.savez_compressed(args.output,Q=Q.values,genes=Q.index.to_numpy(dtype=str),ligands=np.asarray(cols,dtype=str),roles=role.to_numpy(dtype=str),nichenet=nn)
if __name__=="__main__":main()

