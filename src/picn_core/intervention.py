"""Virtual interventions on labelled sample inputs of an already fitted linear model."""
from dataclasses import dataclass
from typing import Callable
import numpy as np
import pandas as pd

def identity(x):
    return x

@dataclass(frozen=True)
class FrozenModel:
    """A is sample x fitted edge, T contrast x sample, Q1 gene x fitted edge.
    The catalog may include additional annotated edges with no downstream fit.
    null contains an orthonormal basis of the FIT design's parameter null space.
    background is the unchanged additive prediction in the output coordinates.
    """
    name: str
    A: pd.DataFrame
    T: pd.DataFrame
    Q1: pd.DataFrame
    theta: pd.Series
    null: pd.DataFrame
    background: pd.DataFrame
    samples: pd.DataFrame
    catalog: pd.DataFrame
    evidence: str
    representative: str
    preprocess: Callable = identity
    Q0: pd.DataFrame | None = None
    # Each switch certificate describes a registered, matched factorial fit.
    switch_certificates: dict | None = None

    off_reference: float | pd.Series = 0.
    # When the nuisance background was estimated jointly, only U U^T F0
    # is sensitive to edge coordinates across equivalent training fits.
    fit_residual_basis: np.ndarray | None = None

    def reference(self):
        if np.isscalar(self.off_reference):
            ref=pd.Series(float(self.off_reference),index=self.A.columns)
        elif isinstance(self.off_reference,pd.Series) and self.off_reference.index.is_unique and set(self.off_reference.index)==set(self.A.columns):
            ref=self.off_reference.reindex(self.A.columns).astype(float)
        else:raise ValueError("off_reference must be finite scalar or keyed by all fitted edges")
        if not np.isfinite(ref.to_numpy()).all():raise ValueError("Nonfinite off_reference")
        return ref

    def validate(self):
        self.reference()
        if self.fit_residual_basis is not None:
            U=np.asarray(self.fit_residual_basis)
            if U.ndim!=2 or U.shape[0]!=len(self.T) or not np.allclose(U.T@U,np.eye(U.shape[1])):
                raise ValueError("Invalid residual basis for fitted background")
        if not self.A.index.equals(self.samples.index) or not self.T.columns.equals(self.A.index):
            raise ValueError("Sample/preprocessing/contrast keys differ")
        edges=self.A.columns
        if not self.Q1.columns.equals(edges) or not self.theta.index.equals(edges) or not self.null.index.equals(edges):
            raise ValueError("Fitted edge order differs")
        if not self.background.index.equals(self.T.index) or not self.background.columns.equals(self.Q1.index):
            raise ValueError("Background output keys differ")
        if not set(edges)<=set(self.catalog.index) or not {'sender','receiver','ligand','receptor','ligand_parts','receptor_parts','profile_id','missing_reason'}.issubset(self.catalog):
            raise ValueError("Incomplete edge catalog")
        if self.Q0 is not None and (not self.Q0.index.equals(self.Q1.index) or not set(self.Q0.columns)<=set(edges) or not self.Q0.columns.is_unique):
            raise ValueError("Q0 requires matching gene and edge keys")
        for x in (self.samples,self.A,self.T,self.Q1,self.catalog,self.null):
            if not x.index.is_unique or not x.columns.is_unique:raise ValueError("Duplicate axis key")
        for x in (self.A,self.T,self.Q1,self.theta,self.null,self.background):
            if not np.isfinite(x.to_numpy(dtype=float)).all():raise ValueError("Nonfinite fitted input")
        N=self.null.to_numpy()
        if not np.allclose(N.T@N,np.eye(N.shape[1]),atol=1e-10):raise ValueError("Invalid null basis")

def select_edges(catalog,kind,target,cell):
    if not isinstance(target,str) or not target.strip():raise ValueError("Empty target")
    if kind=="edge":
        if cell is not None:raise ValueError("An edge ID already defines both endpoints")
        if target not in catalog.index:raise ValueError("Unknown edge ID")
        return [target]
    if kind not in ("ligand","receptor") or not isinstance(cell,str) or not cell.strip():
        raise ValueError("Ligand/receptor selections require a specific cell class")
    if target.upper() in {"UNKNOWN","UNASSIGNED"} or cell.upper() in {"UNKNOWN","UNASSIGNED"}:
        raise ValueError("A biological selector requires an assigned cell and molecular identity")
    cell_col="sender" if kind=="ligand" else "receiver"
    # Delimited components are explicit catalog data, not substring matches.
    hit=catalog[kind].eq(target) | catalog[kind+"_parts"].fillna("").map(lambda s:target in s.split("|"))
    keys=catalog.index[hit&catalog[cell_col].eq(cell)].tolist()
    if not keys:raise ValueError(f"No {kind} match for {cell}/{target}")
    return keys

def map_inputs(m,a):
    x=m.preprocess(a.copy())
    if not isinstance(x,pd.DataFrame) or not x.index.equals(a.index) or not x.columns.equals(a.columns) or not np.isfinite(x.to_numpy()).all():
        raise ValueError("Frozen sample transform changed axes or produced missing values")
    return x

def features(q,h):
    # Output contrast x gene x edge, keeping the original model's units.
    return h.to_numpy()[:,None,:]*q.to_numpy()[None,:,:]

def estimable(rows,null):
    return np.linalg.norm(rows@null,axis=-1)<=1e-10*np.linalg.norm(rows,axis=-1)

def virtual_intervention(model,*,kind,target,cell=None,samples=None,conditions=None,strength=1.,mode="channel_off",on_unavailable="raise"):
    """Apply one intervention. Sample and condition restrictions intersect.
    Returns covered-model values plus separate edge coverage and identifiability."""
    if on_unavailable not in {"return","raise"}:raise ValueError("on_unavailable must be return or raise")
    m=model;m.validate()
    if not np.isfinite(strength) or not 0<=strength<=1:raise ValueError("Strength must lie in [0,1]")
    if mode not in ("channel_off","receptor_switch"):raise ValueError("Unknown intervention mode")
    if mode=="receptor_switch" and (kind!="receptor" or strength not in (0,1)):
        raise ValueError("State switching requires a receptor and a measured endpoint (0 or 1)")
    keys=select_edges(m.catalog,kind,target,cell)
    select=np.ones(len(m.samples),bool)
    if samples is not None:
        if isinstance(samples,str) or not set(samples)<=set(m.samples.index):raise ValueError("Unknown sample or invalid sample list")
        select &= m.samples.index.isin(samples)
    if conditions is not None:
        if "condition" not in m.samples:raise ValueError("Condition selection requires a condition column")
        if isinstance(conditions,str) or not set(conditions)<=set(m.samples.condition):raise ValueError("Unknown condition or invalid condition list")
        select &= m.samples.condition.isin(conditions)
    if not select.any():raise ValueError("Scope contains no samples")
    ids=m.samples.index[select];fitted=[e for e in keys if e in m.A.columns]
    before=map_inputs(m,m.A);changed=m.A.copy()
    H=m.T@before;D=features(m.Q1,H)
    if mode=="channel_off":
        ref=m.reference().loc[fitted]
        changed.loc[ids,fitted]=(1-strength)*changed.loc[ids,fitted]+strength*ref
        after=map_inputs(m,changed)
        mask=pd.DataFrame(False,index=m.A.index,columns=m.A.columns);mask.loc[ids,fitted]=True
        if not np.array_equal(before.to_numpy()[~mask],after.to_numpy()[~mask]):
            raise ValueError("Preprocessing modified an untargeted channel")
        # Retain the rc1 zero-preserving contract for legacy zero-reference channels.
        at_zero=list(ref.index[ref.eq(0)])
        if strength==1 and at_zero and np.any(after.loc[ids,at_zero].to_numpy()!=0):
            raise ValueError("Zero-reference shutdown requires zero-preserving fitted preprocessing")
        Hnew=m.T@after
        F=features(m.Q1,Hnew)
    else:
        certs=m.switch_certificates or {}
        for e in keys:
            cert=certs.get(e,{})
            if e not in fitted or m.Q0 is None or e not in m.Q0 or not np.isfinite(m.Q0[e]).all() or not (
                cert.get('profile_id')==m.catalog.at[e,'profile_id'] and cert.get('matched_context') is True and
                cert.get('receptor')==target and cert.get('same_factorial_fit') is True):
                reason="Matched same-fit Q1/Q0 and receptor intervention evidence required for "+e
                if on_unavailable=="return":
                    return dict(status="MODE_UNAVAILABLE",downstream_status="MODE_UNAVAILABLE",reason=reason,mode=mode,
                                target=target,selected_samples=list(ids),target_edges=keys,delta_response=None)
                raise ValueError(reason)
        # Exposure and coefficient stay fixed. Only the selected sample-edge response vector changes.
        Hnew=H.copy();F=D.copy()
        if strength:
            exposure=before[fitted].copy();exposure.loc[~select,:]=0
            ix=m.A.columns.get_indexer(fitted)
            F[:,:,ix]+=features(m.Q0[fitted]-m.Q1[fitted],m.T@exposure)
    bg=m.background.to_numpy();theta=m.theta.to_numpy()
    baseline=bg+D@theta;perturbed=bg+F@theta
    diff=F-D
    delta=perturbed-baseline
    np.testing.assert_allclose(delta,diff@theta,atol=1e-10,rtol=1e-9)
    N=m.null.to_numpy()
    rows=[]
    for e in keys:
        pos=m.A.columns.get_indexer([e])[0]
        for sid in ids:
            fitted_here=pos>=0
            rows.append(dict(edge=e,sample=sid,condition=m.samples.at[sid,'condition'],covered=fitted_here,
                channel_changed=bool(strength>0),channel_gate_before=1.,channel_gate_after=1-strength if mode=="channel_off" else 1.,
                receptor_state_after='intervened' if mode=="receptor_switch" and strength==1 else 'unchanged',
                sample_A_before=m.A.at[sid,e] if fitted_here else np.nan,sample_A_after=changed.at[sid,e] if fitted_here else np.nan,
                coefficient_identifiable=bool(np.linalg.norm(N[pos])<=1e-10) if fitted_here else None,
                **m.catalog.loc[e].to_dict()))
    wrap=lambda a:pd.DataFrame(a,index=m.T.index,columns=m.Q1.index)
    # D and F here are output-coordinate maps, not D_fit. Fixed external backgrounds
    # do not vary across parameterizations. A fitted nuisance background does.
    delta_id=estimable(diff,N)
    if m.fit_residual_basis is None:
        base_id=estimable(D,N);pert_id=estimable(F,N)
    else:
        U=m.fit_residual_basis
        residual_map=(U.T@D.reshape(len(m.T),-1)).reshape(U.shape[1],D.shape[1],D.shape[2])
        tol=1e-10*np.linalg.norm(D)
        if np.linalg.norm(residual_map@N)>tol:
            raise ValueError("Fit null basis incompatible with fitted background and original input")
        # For jointly fitted nuisance, the fitted training mean is invariant.
        # The perturbed full mean thus varies across equivalent fits only through J_int.
        base_id=np.ones_like(delta_id,dtype=bool);pert_id=delta_id.copy()
    if not fitted and strength>0:
        perturbed=np.full_like(perturbed,np.nan);delta=np.full_like(delta,np.nan)
        delta_id[:]=False;pert_id[:]=False
    return dict(status="COMPUTED",baseline_prediction=wrap(baseline),perturbed_prediction=wrap(perturbed),delta_response=wrap(delta),
        baseline_identifiable=wrap(base_id),perturbed_identifiable=wrap(pert_id),
        delta_identifiable=wrap(delta_id),delta_weights=diff,
        H_before=H,H_after=Hnew,affected=pd.DataFrame(rows),selected_samples=list(ids),
        covered_edges=fitted,uncovered_edges=[e for e in keys if e not in fitted],
        kind=kind,target=target,cell=cell,mode=mode,strength=strength,
        off_reference=m.reference().to_dict(),off_reference_coordinate='sample feature before frozen preprocessing and T',
        training_coordinates='D_fit residual space; whitening when registered',intervention_coordinates='J_int original contrast x gene',
        prediction_scope='covered channels only',whole_target_coverage=(len(keys)==len(fitted)),
        downstream_status='MISSING_DOWNSTREAM' if not fitted else ('PARTIAL_COVERAGE' if len(keys)>len(fitted) else 'COVERED'),
        evidence=m.evidence,representative=m.representative)









