"""Per-context response records and the native R estimator."""
from pathlib import Path
import shutil
import subprocess
import numpy as np
import pandas as pd

AXES = ("Q0", "Q1", "QR")
STATS = ("SE", "lower", "upper", "p", "FDR")
COV = tuple(f"cov_{a}_{b}" for i,a in enumerate(AXES) for b in AXES[i:])
CONTEXT = ("receiver_cell","species","tissue","state","dose","time","intervention_context")
META = ("profile_id","experiment_id","ligand","receptor",*CONTEXT,"perturbation","design",
        "gene_namespace","effect_scale","quantification_method","evidence_status","source","uncertainty_type")
def estimate_response(expression, samples, *, assay, output, block=None, covariates=(), rscript="Rscript"):
    """Fit count or array measurements with explicit library IDs. Accept TSV paths or DataFrames."""
    if assay not in {"counts","log_array"}: raise ValueError("assay must be counts or log_array")
    binary=shutil.which(str(rscript))
    package="DESeq2" if assay=="counts" else "limma"
    if binary is None:
        raise RuntimeError(f"R backend unavailable: configure rscript= with an Rscript executable for {package}")
    probe=subprocess.run([binary,"-e",f"quit(status=if(requireNamespace('{package}',quietly=TRUE)) 0 else 3)"],capture_output=True,text=True)
    if probe.returncode: raise RuntimeError(f"R backend unavailable: {package} is required by {assay} in {binary}. "+probe.stderr[-500:])
    folder=Path(output).resolve()
    folder.mkdir(parents=True,exist_ok=True)
    def filename(obj, name):
        if isinstance(obj,pd.DataFrame):
            p=folder/name
            obj.to_csv(p,sep="\t",na_rep="NA")
            return str(p)
        return str(Path(obj).resolve(strict=True))
    native=Path(__file__).parent
    cmd=[binary,str(native/"fit_cli.R"),str(native/"response.R"),filename(expression,"input.tsv.gz"),
         filename(samples,"samples.tsv"),assay,block or "-",str(folder),*covariates]
    with (folder/"fit.log").open("w",encoding="utf8") as log:
        result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"Response fit failed; see {folder/'fit.log'}")
    return pd.read_csv(folder/"response.tsv",sep="\t",dtype={"gene_id":str},keep_default_na=False,na_values=["NA"])

def prepare_response_dictionary(profiles):
    """profiles is an iterable of (metadata dict, response DataFrame). No significance filter."""
    tables=[]
    seen=set()
    for meta,raw in profiles:
        missing=[k for k in META if not isinstance(meta.get(k),str) or not meta[k].strip()]
        if missing:
            raise ValueError(f"Missing profile metadata: {missing}")
        if meta["profile_id"] in seen:
            raise ValueError("Duplicate profile version")
        seen.add(meta["profile_id"])
        d=raw.copy()
        if "gene_id" not in d or d.gene_id.isna().any() or d.gene_id.astype(str).duplicated().any():
            raise ValueError("Missing or duplicated measurement ID")
        d["gene_id"]=d.gene_id.astype(str)
        if d.gene_id.str.strip().eq("").any(): raise ValueError("Empty gene ID")
        if "fit_state" not in d: d["fit_state"]="CONVERGED"
        if meta["design"] not in {"factorial","stimulation","intervened_stimulation"}: raise ValueError("Invalid design class")
        required=AXES if meta["design"]=="factorial" else (("Q0",) if meta["design"]=="intervened_stimulation" else ("Q1",))
        for axis in required:
            if axis not in d: raise ValueError(f"Missing estimate {axis}")
        fields=[c for a in AXES for c in (a,*(f"{a}_{s}" for s in STATS))]+list(COV)
        for c in fields:
            if c not in d: d[c]=np.nan
            d[c]=pd.to_numeric(d[c],errors="raise")
        if np.isinf(d[fields].to_numpy()).any(): raise ValueError("Infinite effect or uncertainty")
        ok=d.fit_state.eq("CONVERGED")
        if d.loc[ok,list(required)].isna().any().any(): raise ValueError("Missing converged coefficient")
        if meta["design"]!="factorial":
            unobserved=tuple(a for a in AXES if a not in required)
            forbidden=[c for c in fields if c.startswith(unobserved) or (c.startswith("cov_") and c!=f"cov_{required[0]}_{required[0]}")]
            if d[forbidden].notna().any().any(): raise ValueError("Unobserved receptor states and the interaction must remain missing")
        elif not np.allclose(d.loc[ok,"Q1"],d.loc[ok,"Q0"]+d.loc[ok,"QR"],rtol=0,atol=1e-8):
            raise ValueError("Q1 != Q0 + QR")
        for a in AXES:
            se=d[a+"_SE"]
            if (se<0).any(): raise ValueError("Negative SE")
            diag="cov_"+a+"_"+a
            has=d[diag].notna() & se.notna()
            if not np.allclose(d.loc[has,diag],se[has]**2,atol=1e-6,rtol=1e-6):
                raise ValueError("Variance disagrees with same-coefficient SE")
            d[diag]=d[diag].fillna(se**2)
            for stat in ("p","FDR"):
                x=d[a+"_"+stat].dropna()
                if not x.between(0,1).all(): raise ValueError("Invalid probability")
            if (d[a+"_lower"]>d[a+"_upper"]).any(): raise ValueError("Reversed CI")
        # Cov(Q1, X) = Cov(Q0, X) + Cov(QR, X) within a single factorial fit.
        joint=d.dropna(subset=list(COV))
        if len(joint):
            c00,c01,c0r,c11,c1r,crr=joint[list(COV)].to_numpy().T
            if not (np.allclose(c01,c00+c0r,atol=1e-6) and np.allclose(c1r,c0r+crr,atol=1e-6)
                    and np.allclose(c11,c01+c1r,atol=1e-6) and np.all(c0r**2<=c00*crr+1e-6)):
                raise ValueError("Incompatible joint covariance")
        for k in META: d[k]=meta[k]
        tables.append(d)
    if not tables: raise ValueError("Empty dictionary")
    return pd.concat(tables,ignore_index=True,sort=False)

def match_response_context(profile, target, *, axis="Q1"):
    """Strict comparison of explicit context keys. Same-cell transfers can be inspected separately."""
    if axis not in AXES: raise ValueError("Unknown response axis")
    reasons=[]
    def unknown(v): return pd.isna(v) or str(v).strip().upper() in {"","UNKNOWN","UNSPECIFIED","CONFLICT"}
    for k in ("ligand",*CONTEXT):
        a,b=profile.get(k),target.get(k)
        if unknown(a) or unknown(b): reasons.append(k+"_unknown")
        elif a!=b: reasons.append(k+"_mismatch")
    if axis=="QR" and profile.get("design")!="factorial": reasons.append("factorial_contrast_absent")
    if (axis=="Q0" and profile.get("design")=="stimulation") or (axis=="Q1" and profile.get("design")=="intervened_stimulation"):
        reasons.append("receptor_state_absent")
    receptor=profile.get("receptor")
    if axis in {"QR","Q0"} or not unknown(receptor):
        if unknown(receptor) or unknown(target.get("receptor")) or receptor!=target.get("receptor"):
            reasons.append("receptor_unmatched")
    if profile.get("evidence_status") not in {"CONTEXT_VERIFIED","CONDITIONAL_UNIT"}:
        reasons.append("source_evidence_restricted")
    if profile.get("effect_scale")!="log2": reasons.append("scale_unconfirmed")
    if profile.get("gene_namespace")!=target.get("gene_namespace") or unknown(profile.get("gene_namespace")):
        reasons.append("gene_keys_unmatched")
    hard={"receiver_cell_mismatch","receiver_cell_unknown","species_mismatch","species_unknown","ligand_mismatch","ligand_unknown",
          "factorial_contrast_absent","receptor_state_absent","receptor_unmatched","gene_keys_unmatched"}
    status="INELIGIBLE" if hard.intersection(reasons) else ("EXPLORATORY_ONLY" if reasons else "MATCHED")
    return {"status":status,"reasons":reasons,"axis":axis,"profile_id":profile.get("profile_id"),
            "receptor_specific_evidence":axis=="QR" and status=="MATCHED"}



