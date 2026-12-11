"""Frozen normalizers, simulation and null-space diagnostic, reused from the scientific scripts."""
from pathlib import Path
from dataclasses import replace
import numpy as np
import pandas as pd
import json
from scipy.optimize import nnls
from picn_core import fit_network, virtual_intervention
from picn_core.workflow import read_response_dictionary


def transform(z,mp,ref):
    x=z.loc[mp.index];anchor=mp.gene_role.eq('infer')
    def project(v):
        levels,counts=np.unique(v[anchor],return_counts=True)
        target=np.add.reduceat(ref,np.r_[0,counts.cumsum()[:-1]])/counts
        return np.interp(v,levels,target)
    return pd.DataFrame({k:project(v) for k,v in x.items()},index=x.index).groupby(mp.targetENSG).median()

def normalize(frame,training):
    # Each chip gets the same training target. Use average target values over raw-intensity ties.
    if not np.isfinite(frame.to_numpy()).all():raise ValueError('Nonfinite raw probe; review before scoring')
    z=np.log2(frame.clip(lower=1))
    target=np.sort(z[training].to_numpy(),axis=0).mean(axis=1)
    out={}
    for col,v in z.items():
        unique,inv,counts=np.unique(v,return_inverse=True,return_counts=True)
        start=np.r_[0,counts.cumsum()[:-1]]
        out[col]=(np.add.reduceat(target,start)/counts)[inv]
    return pd.DataFrame(out,index=z.index),target

def perm_indices(role,abund,seed):
 rng=np.random.default_rng(seed);ix=np.arange(len(role))
 for s in sorted(set(role)):
  block=ix[role==s]
  for b in np.array_split(block[np.argsort(abund[block],kind='stable')],5):ix[b]=rng.permutation(b)
 return ix

def ci(x):
    v = np.asarray(x, float)
    rng = np.random.default_rng(20261209)
    samples = v[rng.integers(len(v), size=(10000, len(v)))].mean(axis=1)
    return dict(n=len(v), mean=v.mean(), ci_lo=np.quantile(samples,.025), ci_hi=np.quantile(samples,.975))

def simulation():
    print("\n[4/4] Computing controlled collinearity simulation (cosine 0.0 -> 0.99) ...")
    rng = np.random.default_rng(20261209)
    G_i, G_e = 1500, 1500
    cos_grid = [0.0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.92, 0.97, 0.99]
    beta_true = np.array([1.0, 0.8, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    K = len(beta_true)
    rows = []
    for cos_v in cos_grid:
        for rep in range(30):
            # Build Q with controlled cosine between active pair (0,1) and independent distractors
            u1 = rng.normal(size=G_i + G_e); u1 /= np.linalg.norm(u1)
            u2_orth = rng.normal(size=G_i + G_e)
            u2_orth -= (u2_orth @ u1) * u1
            u2_orth /= np.linalg.norm(u2_orth)
            u2 = cos_v * u1 + np.sqrt(max(0.0, 1.0 - cos_v ** 2)) * u2_orth
            Q = np.zeros((G_i + G_e, K))
            Q[:, 0] = u1 * np.sqrt(G_i + G_e) * 0.5
            Q[:, 1] = u2 * np.sqrt(G_i + G_e) * 0.5
            for k in range(2, K):
                uk = rng.normal(size=G_i + G_e)
                Q[:, k] = uk / np.linalg.norm(uk) * np.sqrt(G_i + G_e) * 0.5
            y = Q @ beta_true + rng.normal(scale=0.35, size=G_i + G_e)
            X, F = Q[:G_i], Q[G_i:]
            y_i, y_e = y[:G_i], y[G_i:]
            Gram = X.T @ X
            cs = np.diag(Gram)
            rhs = X.T @ y_i
            pen = 0.05 * cs.mean()
            tri = np.linalg.cholesky(Gram + pen * np.eye(K)).T

            sols = {
                "Independent": rhs / cs,
                "PICN-OLS": np.linalg.lstsq(X, y_i, rcond=None)[0],
                "PICN-Ridge": np.linalg.solve(Gram + pen * np.eye(K), rhs),
                "PICN-NNLS": nnls(tri, np.linalg.solve(tri.T, rhs))[0],
            }
            for m, b in sols.items():
                resp_mse = float(np.mean((F @ b - y_e) ** 2))
                coef_err = float(np.sqrt(np.mean((b[:2] - beta_true[:2]) ** 2)))
                sum_err = float(abs((b[0] + b[1]) - (beta_true[0] + beta_true[1])))
                rows.append(dict(cosine=cos_v, rep=rep, method=m, resp_mse=resp_mse, coef_rmse=coef_err, sum_err=sum_err))
    sim_df = pd.DataFrame(rows)
    return sim_df


def example_fit(directory):
    d=Path(directory)
    def read(n):return pd.read_csv(d/n,sep="\t",index_col=0,keep_default_na=False,na_values=["NA",""])
    a=read("sample_A.tsv");t=read("T.tsv");b=read("B.tsv");cat=read("catalog.tsv.gz");samples=read("samples.tsv")
    y=read("receiver.tsv.gz");dictionary=read_response_dictionary(d/"response.tsv.gz","GSE179611.archs4")
    evidence=json.loads((d/"H_evidence.json").read_text(encoding="utf8"))
    combos=pd.DataFrame({e:[float(cat.at[e,"sender"]==s) for s in ("MG","OL")] for e in a},index=["sum_MG_Tgfb1","sum_OL_Tgfb1"])
    target=dict(receiver_cell="MG",species="mouse",tissue="brain tissue",state="Sham or ischemic tissue",dose="UNKNOWN",
                time="endogenous exposure UNKNOWN",intervention_context="observational injury versus Sham",gene_namespace="ARCHS4 uppercase symbol")
    return fit_network(y,a,dictionary,b,cat,samples,comparison=t,comparison_id=next(iter(evidence.values()))["comparison_operator"],
                       target=target,h_evidence=evidence,scenario_profiles=["GSE179611.archs4"],contrasts=combos)

def tissue_fit(directory):
    fit=example_fit(directory);m=fit["model"]
    direction=m.theta*0
    direction["MG>MG|Tgfb1:Tgfbr1_Tgfbr2"]=1/np.sqrt(2);direction["MG>MG|Tgfb1:Eng"]=-1/np.sqrt(2)
    np.testing.assert_allclose(m.null.values@m.null.values.T@direction,direction,atol=1e-10)
    alt=replace(m,theta=m.theta+direction)
    rows=[]
    for selector,kwargs in [
        ("MG ligand",dict(kind="ligand",target="Tgfb1",cell="MG")),
        ("MG receptor",dict(kind="receptor",target="Tgfbr2",cell="MG")),
        ("one edge",dict(kind="edge",target="MG>MG|Tgfb1:Tgfbr1_Tgfbr2"))]:
        r=virtual_intervention(m,conditions=["MCAO"],**kwargs)
        alt_r=virtual_intervention(alt,conditions=["MCAO"],**kwargs)
        J=r["delta_weights"];N=m.null.to_numpy()
        proj=J@N
        gap=np.linalg.norm(proj,axis=-1)
        norm=np.linalg.norm(J,axis=-1)
        idx=norm>0
        est=gap<=1e-10*norm
        assert np.array_equal(est,r["delta_identifiable"].values)
        rows.append(dict(selector=selector,all_null_max=abs(proj).max(),null_row_norm_max=gap.max(),relative_gap_max=(gap[idx]/norm[idx]).max(),witness_gap=abs(r["delta_response"]-alt_r["delta_response"]).values.max(),tolerance=1e-10,identifiable=est.all(), n_null=N.shape[1],n_channels=N.shape[0],witness_norm=np.linalg.norm(direction),baseline_gap=abs(r["baseline_prediction"]-alt_r["baseline_prediction"]).values.max(),covered_edges="|".join(r["covered_edges"]),uncovered_edges="|".join(r["uncovered_edges"]),output_unit="receiver TMM log2CPM condition contrast"))
    return pd.DataFrame(rows)
