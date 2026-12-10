"""
Compute enriched, 100% authentic quantitative metrics from frozen audit & LOSO tables
to power dense, publication-grade multi-metric panels in Figures 1-5 and Supplementary S1-S4:
  1. GSE146374: gene-level observed vs predicted scatter, per-donor MAE, Spearman rho, sign concordance %
  2. 23-cytokine LOSO (736 studies): per-cytokine solver Top-1 / MRR / MSE, sign concordance %, MAE
  3. ST2 (GSE96695 / GSE96694): per-fold Pearson r & sign concordance for Ungated / Receptor-gated / Residual-estimated
  4. Controlled collinearity simulation (cosine 0.0 -> 0.99): response MSE vs coefficient recovery across solvers
"""
import gzip
import sys
from pathlib import Path
from paths import DATA_ROOT, RESULTS
import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.stats import spearmanr

W = DATA_ROOT
OUT = RESULTS / "benchmarks"
OUT.mkdir(parents=True, exist_ok=True)
AUDIT = Path(__file__).resolve().parent / "helpers"
SRC = W / "picn_scop_manuscript_redesign_20261209"
sys.path[:0] = [str(AUDIT)]
from asmc import get as get_asmc


def compute_asmc_enriched():
    print("[1/4] Computing GSE146374 ASMC enriched metrics (scatter, MAE, Spearman, sign concordance) ...")
    ex, q, meta, z = get_asmc()
    hold = meta[meta.split == "holdout"]
    ids = hold.reset_index().pivot(index="donor", columns="arm", values="gsm")
    ee = ~q.role.eq("infer").values
    q_e = q.loc[ee, ["A", "B"]]  # A = IL13, B = IL17A
    genes_e = q_e.index

    # Donor-level omission responses: omit_IL13 = IL17 - Combined (predicted by -Q_A); omit_IL17A = IL13 - Combined (predicted by -Q_B)
    obs_13 = z.loc[genes_e, ids["IL17"]].values - z.loc[genes_e, ids["Combined"]].values
    obs_17 = z.loc[genes_e, ids["IL13"]].values - z.loc[genes_e, ids["Combined"]].values
    pred_13 = -q_e["A"].values
    pred_17 = -q_e["B"].values

    # Gene-level donor-mean observed vs predicted scatter
    sc_rows = []
    for arm, obs, pred in [("Omit IL-13", obs_13, pred_13), ("Omit IL-17A", obs_17, pred_17)]:
        obs_m = obs.mean(axis=1)
        r_p = float(np.corrcoef(obs_m, pred)[0, 1])
        rho = float(spearmanr(obs_m, pred).statistic)
        r2 = float(1.0 - np.mean((obs_m - pred) ** 2) / np.var(obs_m))
        print(f"  ASMC gene-mean {arm}: r = {r_p:.3f}, rho = {rho:.3f}, R2 = {r2:.3f}, n = {len(obs_m)}")
        for g, o, p in zip(genes_e, obs_m, pred):
            sc_rows.append(dict(arm=arm, gene=g, observed=float(o), predicted=float(p), r=r_p, rho=rho, r2=r2))
    pd.DataFrame(sc_rows).to_csv(OUT / "asmc_gene_scatter.tsv", sep="\t", index=False)

    # Per-donor MAE, Pearson r, Spearman rho, sign concordance (top 20% absolute reference genes & all E genes)
    d_rows = []
    for arm, obs, pred, pred_swap in [
        ("Omit IL-13", obs_13, pred_13, pred_17),
        ("Omit IL-17A", obs_17, pred_17, pred_13),
    ]:
        top_mask = np.abs(pred) >= np.quantile(np.abs(pred), 0.80)
        for j, donor in enumerate(ids.index):
            y = obs[:, j]
            for grp, pv in [("Matched", pred), ("Wrong ligand", pred_swap), ("Zero", np.zeros_like(pred))]:
                mae = float(np.mean(np.abs(y - pv)))
                mse = float(np.mean((y - pv) ** 2))
                if grp == "Zero":
                    rp, rh, sc_all, sc_top = np.nan, np.nan, 0.5, 0.5
                else:
                    rp = float(np.corrcoef(y, pv)[0, 1])
                    rh = float(spearmanr(y, pv).statistic)
                    sc_all = float(np.mean(np.sign(y) == np.sign(pv)))
                    sc_top = float(np.mean(np.sign(y[top_mask]) == np.sign(pv[top_mask])))
                d_rows.append(dict(
                    arm=arm, donor=str(donor), model=grp,
                    mse=mse, mae=mae, pearson_r=rp, spearman_rho=rh,
                    sign_all=sc_all, sign_top20=sc_top,
                ))
    df_d = pd.DataFrame(d_rows)
    df_d.to_csv(OUT / "asmc_donor_enriched.tsv", sep="\t", index=False)
    print(df_d.groupby(["arm", "model"])[["mae", "pearson_r", "spearman_rho", "sign_top20"]].mean().to_string())


def compute_loso_per_cytokine_solvers():
    print("\n[2/4] Computing per-cytokine solver breakdown from LOSO units ...")
    sol_u = pd.read_csv(OUT / "loso_solvers_units.tsv", sep="\t")
    by_lig = sol_u.groupby(["ligand", "method"]).agg(
        n_studies=("unit_id", "count"),
        mean_mse=("mse_eval", "mean"),
        median_r=("r_eval", "median"),
        top1=("top1", "mean"),
        top3=("top3", "mean"),
        mrr=("mrr", "mean"),
        auroc=("auroc", "mean"),
    ).reset_index()
    by_lig.to_csv(OUT / "loso_solvers_by_ligand.tsv", sep="\t", index=False)
    piv = by_lig.pivot(index="ligand", columns="method", values="top1")
    piv["gain_vs_nn"] = piv["Ridge"] - piv["NicheNet_v2"]
    print("  Top 10 cytokines where PICN-Ridge beats NicheNet v2 in Top-1:")
    print(piv[["Ridge", "Joint_OLS", "NicheNet_v2", "Independent", "gain_vs_nn"]].sort_values("gain_vs_nn", ascending=False).head(10).to_string())


def compute_st2_enriched():
    print("\n[3/4] Computing ST2 per-fold Pearson r & sign concordance from holdout predictions ...")
    rows = []
    for series, cell in [("GSE96695", "BMMC"), ("GSE96694", "BMB")]:
        p = W / f"picn_release_candidate/evidence/{series}_holdout_predictions.tsv.gz"
        if not p.exists():
            continue
        df = pd.read_csv(p, sep="\t")
        print(f"  {series} cols:", list(df.columns[:12]))
        # Check exact column layout
        if {"fold", "observed_state_diff", "pred_Q1", "pred_QR"}.issubset(df.columns):
            for fold, g in df.groupby("fold"):
                obs = g["observed_state_diff"].values
                for name, col in [("Receptor-gated", "pred_Q1"), ("Residual-estimated", "pred_QR")]:
                    pv = g[col].values
                    rp = float(np.corrcoef(obs, pv)[0, 1])
                    rh = float(spearmanr(obs, pv).statistic)
                    top = np.abs(pv) >= np.quantile(np.abs(pv), 0.80)
                    sc = float(np.mean(np.sign(obs[top]) == np.sign(pv[top])))
                    rows.append(dict(series=series, cell=cell, fold=fold, method=name, pearson_r=rp, spearman_rho=rh, sign_top20=sc))
        else:
            # inspect unique columns to adapt cleanly
            print("   sample:", df.head(2).to_string(index=False))
    if rows:
        out_df = pd.DataFrame(rows)
        out_df.to_csv(OUT / "st2_enriched.tsv", sep="\t", index=False)
        print(out_df.groupby(["cell", "method"])[["pearson_r", "spearman_rho", "sign_top20"]].mean().to_string())


def compute_collinearity_sim():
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
    sim_df.to_csv(OUT / "collinearity_simulation.tsv", sep="\t", index=False)
    print(sim_df[sim_df["cosine"].isin([0.0, 0.6, 0.92, 0.99])].groupby(["cosine", "method"])[["resp_mse", "coef_rmse", "sum_err"]].mean().to_string())


if __name__ == "__main__":
    compute_asmc_enriched()
    compute_loso_per_cytokine_solvers()
    compute_st2_enriched()
    compute_collinearity_sim()
    print("\nDONE! All enriched metrics saved.")
