"""Fixed-dictionary attribution in explicitly labelled comparison coordinates."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from . import _linear, _bounds
from ._h import validate_evidence
from .response import match_response_context, META

def frame(x,name):
    if not isinstance(x,pd.DataFrame) or not x.index.is_unique or not x.columns.is_unique:
        raise ValueError(name+" requires a DataFrame with unique axes")
    for ax in (x.index,x.columns):
        if not all(isinstance(v,str) and v.strip() for v in ax): raise ValueError(name+" requires explicit string keys")
    return x

def align(x,keys,axis):
    labels=x.axes[axis]
    if set(labels)!=set(keys): raise ValueError("Label set mismatch")
    return x.reindex(keys,axis=axis)

def build_communication_design(receiver,availability,dictionary,background,candidates,*,target,
                               comparison,comparison_id,h_evidence,axis="Q1",y_unit="log2",
                               noise_covariance=None,noise_mode="unknown",scenario_profiles=()):
    """receiver, availability and background are on the original sample axis. Apply T to all three."""
    y=frame(receiver,"Y"); h=align(frame(availability,"H"),y.index,0)
    b=align(frame(background,"B"),y.index,0)
    t=align(frame(comparison,"T"),y.index,1)
    edges=frame(candidates,"candidates")
    h=align(h,edges.index,1)
    if not len(edges) or not len(y) or not len(t) or not len(y.columns): raise ValueError("Empty input axis")
    if not isinstance(comparison_id,str) or not comparison_id.strip() or y_unit!="log2":
        raise ValueError("Register comparison identity and log2 response units")
    if set(h_evidence)!=set(edges.index): raise ValueError("Incomplete H evidence")
    for record in h_evidence.values():
        if any(str(record.get(k,"")).strip().upper() in {"","UNKNOWN","NONE"} for k in ("source","unit","column_scale","normalization","aggregation_unit")):
            raise ValueError("H requires registered source, unit, scale, normalization and aggregation")
    if noise_mode not in {"known","working","unknown"} or (noise_covariance is None)!=(noise_mode=="unknown"):
        raise ValueError("Noise covariance and mode disagree")
    if not all(np.isfinite(v.to_numpy(dtype=float)).all() for v in (h,b,t)):raise ValueError("Nonfinite H, B or T")
    if np.isinf(y.to_numpy(float)).any(): raise ValueError("Infinite tissue expression")
    if not {"ligand","receptor","sender","receiver_cell","profile_id"}.issubset(edges):raise ValueError("Incomplete LR candidate table")
    if len({h_evidence[e].get("unit") for e in edges.index})!=1:
        raise ValueError("H columns need a common declared unit; convert documented units before entry")
    if edges.duplicated(["sender","receiver_cell","ligand","receptor"]).any():
        raise ValueError("Alternative versions of the same biological candidate belong in separate fits")
    matches=[]; columns={}
    for e,row in edges.iterrows():
        ev=h_evidence[e]
        validate_evidence(ev)
        if (ev["edge_context_id"]!=e or ev["sender"]!=row.sender or ev["receiver"]!=row.receiver_cell
            or set(ev["sample_keys"])!=set(y.index) or ev["comparison_operator"]!=comparison_id):
            raise ValueError("H evidence does not describe this design")
        recs=dictionary.loc[dictionary.profile_id==row.profile_id]
        reason={"status":"INELIGIBLE","reasons":["profile_absent"]}
        if not recs.empty:
            if recs[list(META)].drop_duplicates().shape[0]!=1:raise ValueError("Mixed profile metadata")
            reason=match_response_context(recs.iloc[0],dict(target,ligand=row.ligand,receptor=row.receptor),axis=axis)
            if row.receiver_cell!=target.get("receiver_cell"):
                reason["status"]="INELIGIBLE";reason["reasons"].append("candidate_receiver_mismatch")
            measured=recs[recs.fit_state.eq("CONVERGED")].set_index("gene_id")[axis]
            if np.isinf(measured.to_numpy(dtype=float)).any():raise ValueError("Infinite selected response")
            if not measured.index.is_unique: raise ValueError("Duplicate signature gene")
            if not measured.notna().any():
                reason["status"]="INELIGIBLE";reason["reasons"].append("response_absent")
            columns[e]=measured
        matches.append(dict(edge=e,**reason))
    result=dict(edges=list(edges.index),matches=matches,axis=axis,comparison_id=comparison_id,
                h_evidence=h_evidence,noise_mode=noise_mode,comparison_rows=list(t.index))
    allow=set(scenario_profiles)
    if allow-set(edges.profile_id):raise ValueError("Unregistered scenario profile")
    result["scenario_only"]=any(m["status"]=="EXPLORATORY_ONLY" and m.get("profile_id") in allow for m in matches)
    def eligible(m):
        return m["status"]=="MATCHED" or (m["status"]=="EXPLORATORY_ONLY" and m.get("profile_id") in allow
                and axis=="Q1" and "scale_unconfirmed" not in m["reasons"] and "source_evidence_restricted" not in m["reasons"])
    if any(not eligible(m) for m in matches):
        return dict(result,status="INSUFFICIENT_CONTEXT_EVIDENCE")
    q=pd.DataFrame(columns).reindex(y.columns)
    keep=q.notna().all(axis=1)&y.notna().all(axis=0)
    result.update(genes=q.index[keep].tolist(),excluded_genes=q.index[~keep].tolist())
    if not keep.any(): return dict(result,status="MISSING_COMMON_GENES")
    q=q.loc[keep].to_numpy(dtype=float)
    yy=t.to_numpy()@y.loc[:,keep].to_numpy()
    hh=t.to_numpy()@h.to_numpy(); bb=t.to_numpy()@b.to_numpy()
    # Projection-roundoff guard also when T annihilates a constant background column.
    left,s,_=np.linalg.svd(bb,full_matrices=True)
    scale=np.linalg.norm(t,2)*np.linalg.norm(b,2) if b.size else 0.
    rank_b=int(np.sum(s>max(bb.shape)*np.finfo(float).eps*scale))
    u=left[:,rank_b:]
    result.update(background_rank=rank_b,residual_sample_dimension=u.shape[1])
    if not u.shape[1]:return dict(result,status="NO_RESIDUAL_INFORMATION")
    hr=u.T@hh; yr=u.T@yy
    D=_linear.dictionary(q,hr); v=yr.ravel(order="F")
    # Known/working noise refers to the original per-gene x sample observation covariance.
    # Require exact labels before transformation. Unknown covariance incurs no dense square allocation.
    whitening_norm=1.
    if noise_mode!="unknown":
        labels=pd.MultiIndex.from_product([result["genes"],y.index],names=["gene","sample"])
        c=noise_covariance
        if not isinstance(c,pd.DataFrame) or not c.index.is_unique or not c.columns.is_unique or set(c.index)!=set(labels) or set(c.columns)!=set(labels):
            raise ValueError("Covariance must be labelled by retained (gene,sample) observations")
        c=c.reindex(index=labels,columns=labels).to_numpy(dtype=float)
        if not np.isfinite(c).all() or not np.allclose(c,c.T) or np.linalg.eigvalsh(c)[0]<-1e-10*np.linalg.norm(c,2):
            raise ValueError("Invalid covariance")
        transform=np.kron(np.eye(len(q)),u.T@t)
        chol=np.linalg.cholesky(transform@c@transform.T)
        D=solve_triangular(chol,D,lower=True);v=solve_triangular(chol,v,lower=True)
        whitening_norm=1/np.linalg.svd(chol,compute_uv=False)[-1]
    return dict(result,status="READY",D=D,y=v,q=q,hr=hr,yr=yr,u=u,
                whitening_norm=whitening_norm,raw_scale=whitening_norm*np.linalg.norm(t,2)*np.linalg.norm(_linear.dictionary(q,h.to_numpy()),2))

def assess_identifiability(design):
    if design["status"]!="READY":
        return {"structural_state":"NOT_ESTIMABLE" if design["status"]=="NO_RESIDUAL_INFORMATION" else "UNKNOWN_DESIGN","reason":design["status"]}
    D=design["D"]
    # Economy U for tissue-sized stacks. Wide designs need a complete right basis only.
    U,s,V=np.linalg.svd(D,full_matrices=D.shape[0]<D.shape[1])
    tol=max(D.shape)*np.finfo(float).eps*design["raw_scale"]
    r=int(sum(s>tol));n=D.shape[1]
    return dict(structural_state="ESTIMABLE" if r==n else ("PARTIALLY_ESTIMABLE" if r else "NOT_ESTIMABLE"),
                rank=r,singular=s,tolerance=tol,row=V[:r].T,null=V[r:].T,range=U[:,:r],
                condition_number=float(s[0]/s[r-1]) if r==n else None)

def fit_multi_lr_model(design, *, contrasts=None, precision_limit=None, residual_limit=None, hidden_pattern=None):
    geometry=assess_identifiability(design)
    reason=design["status"]
    report=dict(status=reason,geometry=geometry,matches=design["matches"],edges=design["edges"],
                axis=design["axis"],estimand_class="tissue_model_contribution",comparison_id=design["comparison_id"],
                input_state="MISSING_REQUIRED" if reason=="MISSING_COMMON_GENES" else "VALID",
                evidence_state="INSUFFICIENT" if reason=="INSUFFICIENT_CONTEXT_EVIDENCE" else "CONTEXT_MATCHED",
                fit_state="NOT_RUN",calibration_scope="UNAVAILABLE",functions=[],contributions={},
                misfit_state="NOT_ASSESSED",precision_state="UNKNOWN",report_scope="UNSUPPORTED",
                hidden_lr_limit="An omitted component inside col(D) is indistinguishable from a coefficient shift.")
    edges=design["edges"]
    if reason!="READY":
        if any("profile_absent" in m["reasons"] or "response_absent" in m["reasons"] for m in design["matches"]):
            report["input_state"]="MISSING_REQUIRED"
        report["functions"]=[dict(name=e,estimate=None,SE=None,status=reason) for e in edges]
        return report
    if any(v is not None and (not np.isfinite(v) or v<0) for v in (precision_limit,residual_limit)):
        raise ValueError("Invalid prespecified diagnostic limit")
    report.update(h_evidence=design["h_evidence"],background_complement=design["u"],comparison_rows=design["comparison_rows"])
    rank=geometry["rank"]; V=geometry["row"]; U=geometry["range"]; s=geometry["singular"][:rank]
    theta=V@((U.T@design["y"])/s)
    fitted=design["D"]@theta
    residual=design["y"]-fitted
    requests={e:np.eye(len(edges))[i] for i,e in enumerate(edges)}
    if 0 < rank < len(edges):
        requests.update({f"row_space_{j+1}":V[:,j] for j in range(rank)})
    if contrasts is not None:
        contrasts=align(frame(contrasts,"contrasts"),edges,1)
        if set(contrasts.index)&set(requests):raise ValueError("Contrast names collide with edges")
        requests.update({k:v.to_numpy(float) for k,v in contrasts.iterrows()})
    known=design["noise_mode"]=="known"
    conditional_var=design["noise_mode"]!="unknown"
    for name,a in requests.items():
        if not np.isfinite(a).all(): raise ValueError("Nonfinite contrast")
        estimable=np.linalg.norm(a@geometry["null"])<=1e-10*np.linalg.norm(a)
        se=float(np.linalg.norm((a@V)/s)) if estimable and conditional_var else None
        estimate=float(a@theta) if estimable else None
        report["functions"].append(dict(name=name,weights=dict(zip(edges,a)),estimate=estimate,SE=se,
            status="ESTIMABLE" if estimable else "NOT_ESTIMABLE",
            precision="LOW_PRECISION" if se is not None and precision_limit is not None and se>precision_limit
            else ("SE_AVAILABLE" if se is not None else "UNKNOWN")))
        if estimable and name in edges:
            j=edges.index(name)
            report["contributions"][name]=estimate*np.outer(design["hr"][:,j],design["q"][:,j])
    projected=design["hr"]@(theta[:,None]*design["q"].T)
    report["fitted_background_adjusted"]=design["u"]@projected
    report["residual_background_adjusted"]=design["u"]@(design["yr"]-projected)
    norm=float(np.linalg.norm(residual))
    if hidden_pattern is not None:
        z=np.asarray(hidden_pattern,dtype=float)
        if z.shape!=residual.shape or not np.isfinite(z).all():raise ValueError("Expected hidden pattern in effective observation order")
        projection=U@(U.T@z)
        report["hidden_sensitivity"]=dict(absorbable_norm=float(np.linalg.norm(projection)),
                                          detectable_norm=float(np.linalg.norm(z-projection)))
    report.update(status="FITTED",fit_state="CONVERGED",residual=residual,fitted=fitted,residual_norm=norm,
        residual_df=len(residual)-rank,genes=design["genes"],excluded_genes=design["excluded_genes"],
        noise_mode=design["noise_mode"],precision_state="PER_FUNCTION" if conditional_var else "UNKNOWN",
        calibration_scope="CONDITIONAL_FIXED_DICTIONARY" if known else ("WORKING_ONLY" if conditional_var else "UNAVAILABLE"),
        misfit_state="NOT_CALIBRATED" if residual_limit is None else ("LIMIT_EXCEEDED" if norm>residual_limit else "WITHIN_SUPPLIED_LIMIT"),
        report_scope="SINGLE_EDGE" if rank==len(edges) else ("IDENTIFIABLE_FUNCTION" if rank else "FITTED_RESPONSE"))
    if design.get("scenario_only"):
        report.update(evidence_state="EXPLORATORY_TRANSFER_ONLY",report_scope="SCENARIO_ONLY")
    return report

def propagate_uncertainty(design, contrasts, *, q_radii,h_radii,r,eta,sources,scope="SENSITIVITY_ONLY",
                          valid_whitening=False):
    """Use jointly justified column-norm budgets or explicitly labelled sensitivity radii."""
    if design["status"]!="READY":return {"status":"UNAVAILABLE","reason":design["status"]}
    A=align(frame(contrasts,"contrasts"),design["edges"],1)
    edges=design["edges"]
    if set(q_radii)!=set(edges) or set(h_radii)!=set(edges):raise ValueError("Missing labelled error budget")
    a=np.array([q_radii[e] for e in edges]);b=np.array([h_radii[e] for e in edges])
    if not np.isfinite(np.r_[a,b]).all() or np.any(np.r_[a,b]<0): raise ValueError("Invalid column radii")
    if scope!="SENSITIVITY_ONLY" and not (design["noise_mode"]=="known" and valid_whitening):
        raise ValueError("Calibrated intervals require evidence of correct whitening")
    per=a*np.linalg.norm(design["hr"],axis=0)+b*np.linalg.norm(design["q"],axis=0)+a*b
    delta=float(design["whitening_norm"]*np.linalg.norm(per))
    if assess_identifiability(design)["rank"]<len(edges):
        return dict(status="FULL_COLUMN_RANK_CERTIFICATE_UNAVAILABLE",intervals=None,delta=delta)
    result=_bounds.stable_intervals(design["y"],design["D"],A.to_numpy(float),delta=delta,r=r,eta=eta,
            calibration_source=sources,calibration_scope=scope,mode="full",valid_whitening=valid_whitening)
    result.update(contrast_names=A.index.tolist(),column_bounds=dict(zip(edges,per)))
    return result

def generate_attribution_report(fit,path):
    """Write reusable JSON and a flat estimand/uncertainty table. Large numeric arrays remain in NPZ."""
    path=Path(path);path.mkdir(parents=True,exist_ok=True)
    def encode(v):
        if isinstance(v,np.ndarray):return v.tolist()
        if isinstance(v,np.generic):return v.item()
        raise TypeError(type(v).__name__)
    numeric={k:v for k,v in fit.items() if isinstance(v,np.ndarray)}
    numeric.update({"contribution_"+e:v for e,v in fit["contributions"].items()})
    geometry=dict(fit["geometry"])
    if "range" in geometry:numeric["range_basis"]=geometry.pop("range")
    np.savez_compressed(path/"vectors.npz",**numeric)
    details={k:v for k,v in fit.items() if k not in {"geometry","contributions"} and k not in numeric}
    details["geometry"]=geometry
    details["reported_contribution_edges"]=list(fit["contributions"])
    (path/"attribution.json").write_text(json.dumps(details,default=encode,allow_nan=False,indent=2),encoding="utf8")
    pd.DataFrame(fit["functions"]).to_csv(path/"functions.tsv",sep="\t",index=False,na_rep="NA")
    return path/"attribution.json"








