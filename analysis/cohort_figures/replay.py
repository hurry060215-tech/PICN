"""Validate the archived inputs, regenerate selected cohort results and render from those same tables."""
from pathlib import Path
import argparse, csv, gzip, hashlib, json, os, subprocess, tempfile, shutil, sys
from urllib.request import urlopen, Request

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
DATA=HERE/"data"
RDIR=HERE.parent/"figures"
KEYS={
    "f2_errors":["donor","direction"],"f2_differences":["donor","direction","comparator"],
    "f2_ci":["direction","comparator"],"f2_heatmap":["direction","gene_id","unit"],
    "asmc_gene_scatter":["arm","gene"],"asmc_donor_enriched":["arm","donor","model"],
    "reference_units":["dataset","endpoint","unit","reference"],"context_units":["split","fold","donor","scheme"],
    "openpool30_extended_summary":["arm","method"],"openpool30_extended_units":["dataset","arm","donor","method"],
    "native_multicohort_summary":["dataset","target","method","n_candidates"],"native_multicohort_units":["dataset","unit","target","method"],
    "f4_st2":["series","fold","method"],"st2_enriched":["series","fold"],"st2_gene_scatter":["series","fold","gene_id"],
    "f4_geometry":["selector"],"collinearity_simulation":["cosine","rep","method"],"glia_taskA_vs_taskB_summary":["arm","gsm"],
    "f4_external":["series","check","gsm"],
}
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(2**20),b""):h.update(block)
    return h.hexdigest()

def geo(record, cache):
    cache.mkdir(parents=True,exist_ok=True);p=cache/record.file
    if not p.exists():
        with tempfile.TemporaryDirectory(dir=cache) as t:
            tmp=Path(t)/"download"
            with urlopen(Request(record.url,headers={"User-Agent":"PICN-replay"}),timeout=120) as response,tmp.open("wb") as f:
                shutil.copyfileobj(response,f)
            if sha(tmp)!=record.sha256:raise ValueError("GEO download checksum failed: "+record.file)
            tmp.replace(p)
    if sha(p)!=record.sha256:raise ValueError("GEO input checksum failed: "+str(p))
    return p

def stage_file(out,name):
    if name.startswith(("f2_","f4_")):return out/"panel_data/evidence"/(name+".tsv")
    if name in ("reference_units","context_units"):return out/"panel_data/reference"/(name+".tsv")
    return out/"benchmarks"/(name+".tsv")

def compare(name,expected,actual):
    keys=KEYS[name];x=expected.copy();y=actual.copy()
    if set(x)!=set(y):raise ValueError(f"{name}: column mismatch {set(x)^set(y)}")
    for frame in [x,y]:
        for key in keys:
            frame[key]=frame[key].astype(str)
        if frame.duplicated(keys).any():raise ValueError(f"{name}: duplicate keys {keys}")
        frame.set_index(keys,inplace=True);frame.sort_index(inplace=True)
    if x.index.tolist()!=y.index.tolist():raise ValueError(f"{name}: mismatched evaluation units")
    maxerr=0.
    for col in x:
        if pd.api.types.is_numeric_dtype(x[col]) and pd.api.types.is_numeric_dtype(y[col]):
            a,b=x[col].to_numpy(float),y[col].to_numpy(float)
            np.testing.assert_allclose(a,b,atol=1e-9,rtol=1e-9,equal_nan=True,err_msg=f"{name}.{col}")
            delta=np.abs(a-b); finite=delta[np.isfinite(delta)]
            if len(finite):maxerr=max(maxerr,float(finite.max()))
        else:pd.testing.assert_series_equal(x[col].fillna(""), y[col].fillna(""),check_dtype=False)
    return maxerr

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--mode",choices=["render","results"],default="results")
    p.add_argument("--figures",type=int,choices=[1,3,4],nargs="+",default=[1,3,4])
    p.add_argument("--cache",type=Path,default=Path("inputs/geo_cohort"))
    args=p.parse_args();figs=sorted(set(args.figures));out=args.out.resolve()
    if out.exists() and any(out.iterdir()):raise SystemExit("Choose an empty output directory.")
    out.mkdir(parents=True,exist_ok=True)
    with (out/"R_environment.log").open("w",encoding="utf8") as log:
        subprocess.run(["Rscript","--vanilla",str(HERE/"environment.R"),str(HERE/"r_packages.tsv")],stdout=log,stderr=subprocess.STDOUT,check=True)
    assets=pd.read_csv(HERE/"assets.tsv",sep="\t")
    for row in csv.DictReader((HERE/"resource_hashes.tsv").open(encoding="utf8"),delimiter="\t"):
        if sha(HERE/row["path"])!=row["sha256"]:raise ValueError(f"Resource checksum mismatch: {row['path']}")
    panels={};expected={}
    for a in assets.itertuples():
        if a.figure not in figs or a.role!="renderer input":continue
        name=a.file.split(".")[0];dest=stage_file(out,name);dest.parent.mkdir(parents=True,exist_ok=True)
        with gzip.open(DATA/a.file,"rb") as f:dest.write_bytes(f.read())
        expected[name]=pd.read_csv(dest,sep="\t")
        panels[name]=dict(figure=a.figure,rows=len(expected[name]),origin="frozen panel data",max_abs_diff=None)
    if args.mode=="results":
        import study_replay as science
        files={a.series:geo(a,args.cache.resolve()) for a in pd.read_csv(HERE/"geo_inputs.tsv",sep="\t").itertuples() if (a.series=="GSE146374_metadata" and 3 in figs) or (a.series=="GSE146374" and set(figs)&{1,3}) or (a.series!="GSE146374" and 4 in figs)}
        new={}
        if set(figs)&{1,3}:
            q,role,abundance,donors,resp=science.asmc(files["GSE146374"],DATA)
            if 1 in figs:new.update(science.figure_one(q,role,abundance,donors,resp,DATA))
            if 3 in figs:
                from reference_replay import reference_scores,context_scores
                new.update(science.figure_three(q,role,donors,resp,DATA))
                new["reference_units"]=reference_scores(DATA,q.index,donors,resp)
                new["context_units"]=context_scores(files["GSE146374_metadata"],files["GSE146374"],DATA)
        if 4 in figs:
            tables=[science.st2(ds,files[ds],DATA,out/"limma") for ds in ["GSE96695","GSE96694"]]
            new.update({k:pd.concat([d[k] for d in tables],ignore_index=True) for k in tables[0]})
            new["collinearity_simulation"]=science.simulation()
            new["f4_geometry"]=science.tissue_fit(HERE/"geometry")
            new["f4_external"]=science.external(DATA)
            g=science.read_asset(DATA,"glial_library_controls")
            g["method"]=np.where(g.Q.eq("real"),g.model,"shuffled")
            new["glia_taskA_vs_taskB_summary"]=g.pivot_table(index=["arm","gsm"],columns="method",values="MSE").reset_index()
        for name,frame in new.items():
            err=compare(name,expected[name],frame)
            panels[name].update(origin="recomputed",max_abs_diff=err)
            keys=KEYS[name]
            index=expected[name][keys].astype(str).apply(tuple,axis=1)
            frame=frame.copy()
            frame.index=frame[keys].astype(str).apply(tuple,axis=1)
            frame=frame.reindex(index)
            frame[expected[name].columns].to_csv(stage_file(out,name),sep="\t",index=False,na_rep="NA")
    env=dict(os.environ,PICN_RESULTS=str(out),PICN_DATA_ROOT=str(out/"unused"))
    for i in figs:
        with (out/f"Figure{i}_R.log").open("w",encoding="utf8") as log:
            subprocess.run(["Rscript","--vanilla",str(RDIR/f"draw_figure{i}.R")],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    report={"mode":args.mode,"figures":figs,"python":sys.version,"tables":panels,
            "outputs":{f.name:sha(f) for f in sorted((out/"figures").glob("Figure*"))}}
    (out/"replay.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    print("Figures",figs,";",sum(x["origin"]=="recomputed" for x in panels.values()),"recomputed tables;",len(panels),"verified inputs")
if __name__=="__main__":main()

