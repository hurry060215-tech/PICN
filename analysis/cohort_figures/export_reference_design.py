"""Build traceable two-column transfer inputs using the published study-screening workflow."""
import argparse,json,sys
from pathlib import Path
import pandas as pd
import numpy as np

def main():
    parser=argparse.ArgumentParser();parser.add_argument("workspace",type=Path);parser.add_argument("output",type=Path)
    args=parser.parse_args();w=args.workspace.resolve();p=args.output
    sys.path.insert(0,str(w/"picn_scop_manuscript_redesign_20261209/reference"))
    import compare as c
    c.save=lambda *_:None  # read-only extraction from existing study assets
    refs=c.references();q,ir,mapper,_,_=c.asmc()
    def pack(name,D,ir,extra):
        d={k:v.to_numpy() for k,v in D.items()}
        np.savez_compressed(p/(name+".npz"),**d, genes=ir.index.to_numpy(dtype=str),
            inference=ir.to_numpy(dtype=bool),ligands=D["matched"].columns.to_numpy(dtype=str),**extra)
    D,role=c.common_refs(q,ir,mapper,refs);pack("ref_ASMC",D,role,{})
    old=c.ROOT/"response_decomposition"
    base=c.read(old/"training_dictionary.tsv.gz",dtype={"gene_id":str}).set_index("gene_id")
    mapper=c.one_to_one(c.read(c.I/"entrez_symbol.tsv",dtype=str),"ENTREZID","SYMBOL")
    for name,folder,suffix in [("ref_combo",old,None),("ref_IL4",c.ROOT/"external_validation","_paired_single_full"),("ref_increment",c.ROOT/"external_validation","_paired_combo_increment")]:
        ext=suffix is not None
        roles=c.read(folder/"external_gene_roles.tsv",dtype={"gene_id":str}).set_index("gene_id").role if ext else base.role
        D,role=c.common_refs(base.loc[roles.index,["IL4","IL6"]],roles.isin(["inference","infer"]),mapper,refs)
        pred=c.read(folder/("inverse_predictions.tsv.gz" if ext else "evaluation_genes.tsv.gz"),dtype={"gene_id":str})
        donors=c.read(folder/"inverse_coefficients.tsv").set_index("query").donor if ext else None
        units=[];queries=[];observed=[]
        for di in sorted((folder/"core").iterdir()):
            k=di.name
            if ext and not k.endswith(suffix):continue
            geo=json.loads((di/"attribution.json").read_text());v=np.load(di/"vectors.npz")
            inf=pd.Series((v["residual"]+v["fitted"]).ravel(),index=pd.Index(geo["genes"]).astype(str))
            ev=pred[pred["query"].eq(k)].set_index("gene_id").observed
            obs=pd.concat([inf,ev]);assert obs.index.is_unique
            observed.append(obs.loc[role.index].to_numpy());units.append(str(donors[k] if ext else k));queries.append(k)
        pack(name,D,role,{"units":np.asarray(units),"query_keys":np.asarray(queries),"observed":np.stack(observed,axis=1)})
if __name__=="__main__":main()

