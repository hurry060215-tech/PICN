"""Portable assembly of the published fixed-dictionary model and its intervention adapter."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from .response import META, prepare_response_dictionary, match_response_context
from .attribution import frame,align,build_communication_design,fit_multi_lr_model
from .intervention import FrozenModel,map_inputs

def read_response_dictionary(path, profile_ids=None):
    """Read self-contained cross-language TSV(.gz), optionally streaming a subset. Requires no R."""
    requested=None if profile_ids is None else set(profile_ids)
    if isinstance(profile_ids,str): requested={profile_ids}
    tables=[]
    for block in pd.read_csv(path,sep="\t",dtype={"gene_id":str},keep_default_na=False,na_values=["NA",""],
                             chunksize=30000):
        if requested is not None:block=block[block.profile_id.isin(requested)]
        if not block.empty:tables.append(block)
    if not tables:raise ValueError("No requested profile is present")
    raw=pd.concat(tables,ignore_index=True)
    if requested is not None and requested!=set(raw.profile_id):raise ValueError("Requested profile ID missing")
    profiles=[]
    for pid,group in raw.groupby("profile_id",sort=False):
        meta=group[list(META)].drop_duplicates()
        if len(meta)!=1:raise ValueError("Mixed metadata for "+pid)
        profiles.append((meta.iloc[0].to_dict(),group))
    return prepare_response_dictionary(profiles)

def fit_network(receiver,availability,dictionary,background,catalog,samples,*,comparison,comparison_id,
                target,h_evidence,scenario_profiles=(),contrasts=None):
    """Fit the covered Q1 subsystem on fixed input units; retain the entire catalog for selectors."""
    cat=frame(catalog,"catalog").copy()
    needed={"sender","receiver","ligand","receptor","ligand_parts","receptor_parts","profile_id","missing_reason"}
    if not needed<=set(cat):raise ValueError("Missing catalog fields: "+str(sorted(needed-set(cat))))
    A=align(frame(availability,"sample availability"),receiver.index,0)
    if not set(A)<=set(cat.index):raise ValueError("Availability refers to an unknown edge")
    if not np.isfinite(A.to_numpy(float)).all():raise ValueError("Nonfinite sample availability")
    eligible=[];coverage=[]
    for e,row in cat.iterrows():
        rec=dictionary[dictionary.profile_id.eq(row.profile_id)] if e in A else None
        reason=None
        if e not in A:reason="sample availability outside fitted input"
        elif rec.empty:reason="response profile unavailable"
        elif row.receiver!=target["receiver_cell"]:reason="receiver mismatch"
        else:
            match=match_response_context(rec.iloc[0],dict(target,ligand=row.ligand,receptor=row.receptor))
            if match["status"]!="MATCHED" and not (match["status"]=="EXPLORATORY_ONLY" and row.profile_id in scenario_profiles and
                not {"source_evidence_restricted","scale_unconfirmed"}.intersection(match["reasons"])):
                reason=";".join(match["reasons"])
            elif not rec.loc[rec.fit_state.eq("CONVERGED"),"Q1"].notna().any():reason="no fitted Q1"
        if reason is None:eligible.append(e)
        else:cat.at[e,"missing_reason"]=reason if pd.isna(row.missing_reason) or not row.missing_reason else str(row.missing_reason)+"; "+reason
        coverage.append(dict(edge=e,profile_id=row.profile_id,covered=reason is None,reason=reason))
    coverage=pd.DataFrame(coverage)
    if not eligible:return dict(status="NO_COVERED_CHANNELS",model=None,coverage=coverage,fit=None)
    A=A[eligible];entries=cat.loc[eligible].rename(columns={"receiver":"receiver_cell"})
    design=build_communication_design(receiver,A,dictionary,background,entries,target=target,comparison=comparison,
              comparison_id=comparison_id,h_evidence={e:h_evidence[e] for e in eligible},
              scenario_profiles=set(scenario_profiles)&set(entries.profile_id))
    fit=fit_multi_lr_model(design,contrasts=contrasts)
    if fit["status"]!="FITTED":return dict(status=fit["status"],model=None,coverage=coverage,fit=fit)
    geo=fit["geometry"]
    if geo["rank"]==len(eligible):
        theta=np.array([next(x["estimate"] for x in fit["functions"] if x["name"]==e) for e in eligible])
    elif geo["rank"]:
        coords=[next(x["estimate"] for x in fit["functions"] if x["name"]==f"row_space_{j+1}") for j in range(geo["rank"])]
        theta=geo["row"]@coords
    else:theta=np.zeros(len(eligible))
    q=pd.DataFrame(design["q"],index=design["genes"],columns=eligible)
    T=align(comparison,receiver.index,1)
    remainder=T@receiver[q.index]-(T@A).mul(theta,axis=1)@q.T
    U=design["u"]
    bg=pd.DataFrame(remainder.to_numpy()-U@(U.T@remainder.to_numpy()),index=T.index,columns=q.index)
    # Only a matched factorial profile may authorize an endpoint switch.
    q0={};cert={}
    for e,row in entries.iterrows():
        rec=dictionary[dictionary.profile_id.eq(row.profile_id)]
        match=match_response_context(rec.iloc[0],dict(target,ligand=row.ligand,receptor=row.receptor),axis="QR")
        if match["status"]=="MATCHED" and rec.iloc[0].design=="factorial":
            v=rec.set_index("gene_id").Q0.reindex(q.index)
            if v.notna().all():
                q0[e]=v;cert[e]=dict(profile_id=row.profile_id,receptor=row.receptor,matched_context=True,same_factorial_fit=True)
    model=FrozenModel(comparison_id,A,T,q,pd.Series(theta,index=eligible),pd.DataFrame(geo["null"],index=eligible),
             bg,align(frame(samples,"samples"),A.index,0),cat,fit["evidence_state"],"unpenalized minimum-norm representative",
             Q0=pd.DataFrame(q0) if q0 else None,switch_certificates=cert,fit_residual_basis=U)
    model.validate()
    return dict(status=fit["status"],model=model,coverage=coverage,fit=fit)

def predict_baseline(model):
    model.validate()
    return model.background+(model.T@map_inputs(model,model.A)).mul(model.theta,axis=1)@model.Q1.T

def export_intervention(result,path):
    path=Path(path);path.mkdir(parents=True,exist_ok=True)
    for k,v in result.items():
        if isinstance(v,pd.DataFrame):v.to_csv(path/(k+".tsv.gz"),sep="\t",na_rep="NA")
    missing=[]
    for edge in result.get("uncovered_edges",[]):
        row=result["affected"].loc[result["affected"].edge.eq(edge)].iloc[0]
        for contrast in result["baseline_prediction"].index:
            missing.append(dict(contrast=contrast,edge=edge,receiver=row.receiver,reason=row.missing_reason,
                                baseline_prediction=np.nan,perturbed_prediction=np.nan,delta_response=np.nan))
    columns=["contrast","edge","receiver","reason","baseline_prediction","perturbed_prediction","delta_response"]
    pd.DataFrame(missing,columns=columns).to_csv(path/"uncovered_responses.tsv",sep="\t",index=False,na_rep="NA")
    meta={k:v for k,v in result.items() if not isinstance(v,(pd.DataFrame,np.ndarray))}
    (path/"scenario.json").write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding="utf8")

def plot_intervention(result,path):
    """Write a per-gene signed effect distribution for every output contrast."""
    if result.get("status")!="COMPUTED" or result["delta_response"].isna().all().all():
        raise ValueError("No covered downstream response for plotting")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(7,3.8),layout="constrained")
    for label,row in result["delta_response"].iterrows():
        ax.plot(np.linspace(0,1,len(row)),np.sort(row),label=label)
    ax.axhline(0,color="gray",lw=.65);ax.set(xlabel="Gene quantile",ylabel="Predicted change",title="Covered response under fixed parameters")
    ax.legend(frameon=False,fontsize=8);fig.savefig(path);plt.close(fig)



