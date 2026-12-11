"""Submitted 30-candidate score equations with array inputs; tables are returned to the replay driver."""
import numpy as np
import pandas as pd
from scipy.optimize import nnls
from sklearn.linear_model import Lasso, ElasticNet
from sklearn.metrics import roc_auc_score, average_precision_score

def bootstrap_ci(arr, n_boot=2000, seed=20261209):
    arr = np.asarray(arr, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) < 2:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    means = arr[idx].mean(axis=1)
    return float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def score(Q, roles, nn_inf, responses, donors):
    ii=roles.eq("infer").to_numpy()
    ee=roles.eq("evaluate").to_numpy()
    ligs=list(Q.columns)
    K=len(ligs)
    X = Q.values[ii]
    F = Q.values[ee]
    Gram = X.T @ X
    cs = np.diag(Gram)
    pen = 0.05 * cs.mean()
    tri = np.linalg.cholesky(Gram + pen * np.eye(K)).T


    unit_rows = []

    for arm in ["IL13", "IL17", "Combined"]:
        y = responses[arm]
        y_i = y[ii]
        y_e = y[ee]
        rhs = X.T @ y_i

        b_ind = rhs / cs[:, None]
        b_ind_pos = np.clip(b_ind, 0, None)
        b_ols = np.linalg.lstsq(X, y_i, rcond=None)[0]
        b_ridge = np.linalg.solve(Gram + pen * np.eye(K), rhs)
        rhs2 = np.linalg.solve(tri.T, rhs)
        b_full = np.stack([nnls(tri, b)[0] for b in rhs2.T], axis=1)

        # LASSO & ElasticNet across donors (alpha calibrated to log2FC scale)
        b_lasso = np.zeros((K, y_i.shape[1]))
        b_enet = np.zeros((K, y_i.shape[1]))
        for d_idx in range(y_i.shape[1]):
            m_l = Lasso(alpha=0.002, fit_intercept=False, max_iter=3000).fit(X, y_i[:, d_idx])
            b_lasso[:, d_idx] = m_l.coef_
            m_e = ElasticNet(alpha=0.004, l1_ratio=0.5, fit_intercept=False, max_iter=3000).fit(X, y_i[:, d_idx])
            b_enet[:, d_idx] = m_e.coef_

        # NicheNet v2 Pearson scores on I genes
        nn_scores = np.full((K, y_i.shape[1]), np.nan)
        for d_idx in range(y_i.shape[1]):
            yi = y_i[:, d_idx]
            yi_z = (yi - yi.mean()) / (yi.std() if yi.std() > 1e-12 else 1.0)
            for j in range(K):
                if np.all(np.isfinite(nn_inf[:, j])):
                    nn_scores[j, d_idx] = float(np.mean(nn_inf[:, j] * yi_z))

        mask = np.array([l in ({"IL13"} if arm == "IL13" else {"IL17A"} if arm == "IL17" else {"IL13", "IL17A"}) for l in ligs])
        ntrue = int(mask.sum())

        models = [
            ("Zero", np.zeros_like(b_ind), True, False),
            ("Indep_Q_sum", b_ind_pos, True, True),
            ("Indep_OLS", b_ind, True, True),
            ("Joint_OLS", b_ols, True, True),
            ("Ridge", b_ridge, True, True),
            ("LASSO", b_lasso, True, True),
            ("ElasticNet", b_enet, True, True),
            ("Full_PICN", b_full, True, True),
            ("NicheNet_v2", nn_scores, False, True),
        ]
        for mname, B, has_resp, has_rank in models:
            for d_idx, donor in enumerate(donors):
                if has_resp:
                    err = F @ B[:, d_idx] - y_e[:, d_idx]
                    mse = float(np.mean(err ** 2))
                else:
                    mse = np.nan
                if has_rank:
                    sc = B[:, d_idx]
                    sc_fill = np.where(np.isfinite(sc), sc, np.nanmin(sc[np.isfinite(sc)]) - 1.0)
                    cutoff = np.sort(sc_fill)[-ntrue]
                    above = sc_fill > cutoff
                    tie = sc_fill == cutoff
                    rec = float((mask[above].sum() + (ntrue - above.sum()) * mask[tie].mean()) / ntrue)
                    ap = float(average_precision_score(mask, sc_fill))
                    auc = float(roc_auc_score(mask, sc_fill))
                else:
                    rec = np.nan
                    ap = np.nan
                    auc = np.nan
                unit_rows.append(dict(
                    dataset="GSE146374_openpool30", arm=arm, donor=donor, method=mname,
                    mse=mse, recall_at_k=rec, ap=ap, auroc=auc,
                ))

    df = pd.DataFrame(unit_rows)
    # Summarize across arms & overall
    sum_rows = []
    for (arm, m), g in df.groupby(["arm", "method"]):
        lo_m, hi_m = bootstrap_ci(g["mse"]) if g["mse"].notna().any() else (np.nan, np.nan)
        sum_rows.append(dict(
            arm=arm, method=m, n_donors=len(g),
            mean_mse=g["mse"].mean(), lo_mse=lo_m, hi_mse=hi_m,
            recall_at_k=g["recall_at_k"].mean(), ap=g["ap"].mean(), auroc=g["auroc"].mean(),
        ))
    # Overall donor-averaged across 3 arms
    ov = df.groupby(["donor", "method"])[["mse", "recall_at_k", "ap", "auroc"]].mean().reset_index()
    for m, g in ov.groupby("method"):
        lo_m, hi_m = bootstrap_ci(g["mse"]) if g["mse"].notna().any() else (np.nan, np.nan)
        sum_rows.append(dict(
            arm="All_3_arms", method=m, n_donors=len(g),
            mean_mse=g["mse"].mean(), lo_mse=lo_m, hi_mse=hi_m,
            recall_at_k=g["recall_at_k"].mean(), ap=g["ap"].mean(), auroc=g["auroc"].mean(),
        ))
    sdf = pd.DataFrame(sum_rows)
    return df, sdf
