"""Check new numerical tables against the archival PICN production snapshot."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, required=True)
    p.add_argument("--archived", type=Path, required=True, help="Original frozen benchmarks directory")
    a=p.parse_args()
    rows=[]
    for new in sorted((a.results / "benchmarks").glob("*.tsv")):
        if new.name=="scalability_benchmark.tsv":
            continue
        df=pd.read_csv(new,sep="\t")
        old=pd.read_csv(a.archived / new.name,sep="\t")
        if new.name=="ismb_final_paired_stats.tsv":
            old=old[old.group=="LOSO_paired"]
        if new.name=="loso_cluster_and_observed_audit.tsv":
            old=old[old.section!="TaskA_observed_broad"]
        old=old.reset_index(drop=True)
        assert list(old.columns)==list(df.columns) and len(old)==len(df)
        for k in df.columns:
            if pd.api.types.is_numeric_dtype(df[k]):
                x,y=df[k].to_numpy(float),old[k].to_numpy(float)
                np.testing.assert_allclose(x,y,atol=1e-9,rtol=1e-9,equal_nan=True,err_msg=f"{new.name}.{k}")
                finite=np.isfinite(x)&np.isfinite(y)
                delta=np.max(np.abs(x[finite]-y[finite]),initial=0.)
            else:
                pd.testing.assert_series_equal(df[k],old[k])
                delta=0.
            rows.append(dict(file=new.name,field=k,rows=len(df),max_abs_error=delta))
    d=pd.DataFrame(rows)
    assert d.file.nunique()==12 and len(d)==152
    d.to_csv(a.results/"replay_comparison.tsv",sep="\t",index=False)
    print(d.file.nunique(), "tables;",len(d),"columns; max absolute error",d.max_abs_error.max())

if __name__=="__main__":main()

