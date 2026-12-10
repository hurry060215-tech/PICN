"""
Large-scale Leave-One-Study-Out (LOSO) Multi-Ligand Perturbation Benchmark + Scalability Benchmark.
Uses local traceable CytoSig differential expression corpus (diff.merge.gz + diff.merge.info)
and NicheNet v2 ligand-target regulatory potential matrix.
Strict zero-leakage protocol:
  - Every statistical unit is one independent study x ligand (multiple doses/durations within
    a study are collapsed before evaluation).
  - For every held-out study s, all reference dictionaries Q^(-s) strictly exclude study s.
  - Inference (I) and evaluation (E) gene sets are strictly disjoint (deterministic parity split).
Outputs frozen TSVs to picn_polished_manuscript_20261209/benchmarks/.
"""
import gzip
import os
import re
import time
import tracemalloc
from pathlib import Path
from paths import DATA_ROOT, RESULTS
from corpus_keys import verified_header

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from sklearn.linear_model import ElasticNet, Lasso, Ridge
from sklearn.metrics import roc_auc_score

OUT_DIR = RESULTS / "benchmarks"
OUT_DIR.mkdir(parents=True, exist_ok=True)

REF_DIR = DATA_ROOT / "picn_scop_manuscript_redesign_20261209/reference"
INFO_PATH = DATA_ROOT / "picn_four_figure_run_20261209/level1/original_inputs/diff.merge.info"
DIFF_PATH = REF_DIR / "diff.merge.gz"
NICHENET_PATH = DATA_ROOT / "picn_nature_redesign_20261209/data/nichenet_v2_lt.tsv.gz"

# Transparent alias map from CytoSig ligand names to HGNC symbols in NicheNet v2
LIGAND_TO_HGNC = {
    "TGFB1": "TGFB1",
    "TNFA": "TNF",
    "IFNG": "IFNG",
    "IFNA": "IFNA1",
    "IL1B": "IL1B",
    "IFNB": "IFNB1",
    "IL4": "IL4",
    "IL10": "IL10",
    "EGF": "EGF",
    "IL13": "IL13",
    "IL6": "IL6",
    "IL2": "IL2",
    "IL17A": "IL17A",
    "BMP4": "BMP4",
    "VEGFA": "VEGFA",
    "GMCSF": "CSF2",
    "WNT3A": "WNT3A",
    "FGF2": "FGF2",
    "CXCL12": "CXCL12",
    "MCSF": "CSF1",
    "IGF1": "IGF1",
    "IL22": "IL22",
    "Activin A": "INHBA",
    "BMP2": "BMP2",
    "HGF": "HGF",
}


def bootstrap_ci(arr, n_boot=2000, seed=20261209):
    arr = np.asarray(arr, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) < 2:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    means = arr[idx].mean(axis=1)
    return float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def pearson_r(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    sa = a.std()
    sb = b.std()
    if sa < 1e-12 or sb < 1e-12:
        return np.nan
    return float(np.corrcoef(a, b)[0, 1])


def normalize_cell(x):
    s = str(x).strip().lower()
    s = re.sub(r"\s+", " ", s)
    return s


def load_corpus():
    print("[1/4] Loading diff.merge.info and diff.merge.gz ...")
    info = pd.read_csv(INFO_PATH, sep="\t", index_col=0)
    info["study"] = info.index.to_series().str.extract(r"(GSE[0-9]+|E-[A-Z]+-[0-9]+|SRP[0-9]+)", expand=False)
    info["cell_norm"] = info["Condition"].map(normalize_cell)
    info = info.dropna(subset=["study", "Treatment"]).copy()

    # Keep top 25 ligands with >= 10 distinct studies
    lig_counts = info.groupby("Treatment")["study"].nunique()
    ligands = sorted(lig_counts[lig_counts >= 10].index.tolist(), key=lambda l: (-lig_counts[l], l))
    sub_info = info[info["Treatment"].isin(ligands)].copy()
    print(f"  Selected {len(ligands)} ligands with >=10 studies ({len(sub_info)} contrasts, {sub_info['study'].nunique()} unique studies)")

    hdr = verified_header(DIFF_PATH, sub_info.index)
    names = ["symbol", *hdr]
    keep_cols = sub_info.index.tolist()
    sub_info = sub_info.loc[keep_cols].copy()

    mat = pd.read_csv(
        DIFF_PATH,
        sep="\t",
        skiprows=1,
        names=names,
        usecols=["symbol", *keep_cols],
        index_col="symbol",
    ).replace([np.inf, -np.inf], np.nan)

    # Collapse multiple doses/durations within each (Treatment, study) into one study-level profile
    # Also retain predominant cell type for context-matching analysis
    unit_meta = []
    unit_cols = {}
    for (lig, study), g in sub_info.groupby(["Treatment", "study"]):
        uid = f"{lig}__{study}"
        vals = mat[g.index].mean(axis=1)
        # Mode cell type in that study x ligand
        cell_counts = g["cell_norm"].value_counts()
        cell = cell_counts.index[0]
        unit_cols[uid] = vals
        unit_meta.append(dict(unit_id=uid, ligand=lig, study=study, cell=cell, n_contrasts=len(g)))

    unit_df = pd.DataFrame(unit_cols)
    meta_df = pd.DataFrame(unit_meta).set_index("unit_id")

    # Filter to high-coverage gene universe (>=95% finite across study units, then fill residual NaN with 0 only?
    # Better: keep genes finite in >=98% of units and drop remaining NaNs per unit or filter strict complete genes)
    finite_frac = np.isfinite(unit_df.values).mean(axis=1)
    genes = unit_df.index[finite_frac >= 0.95]
    unit_df = unit_df.loc[genes].copy()
    # Keep only units with >=95% finite on these genes; impute tiny <5% missing entries with 0 (neutral log2FC)
    unit_finite = np.isfinite(unit_df.values).mean(axis=0)
    keep_units = unit_df.columns[unit_finite >= 0.95]
    unit_df = unit_df[keep_units].fillna(0.0)
    meta_df = meta_df.loc[keep_units].copy()

    # Re-verify >=10 studies per ligand after QC
    vc = meta_df.groupby("ligand")["study"].nunique()
    ligands = sorted(vc[vc >= 10].index.tolist(), key=lambda l: (-vc[l], l))
    meta_df = meta_df[meta_df["ligand"].isin(ligands)].copy()
    unit_df = unit_df[meta_df.index].copy()

    print(f"  After QC: {len(ligands)} ligands, {len(meta_df)} study-level units, {len(unit_df)} genes")
    axis = OUT_DIR.parent / "axes"
    axis.mkdir(parents=True, exist_ok=True)
    ordered_genes = sorted(unit_df.index)
    pd.DataFrame({"gene": ordered_genes, "role": ["inference" if i % 2 == 0 else "evaluation" for i in range(len(ordered_genes))]}).to_csv(axis / "genes.tsv", sep="\t", index=False)
    pd.Series(ligands, name="ligand").to_csv(axis / "ligands.tsv", sep="\t", index=False)
    meta_df.to_csv(axis / "units.tsv", sep="\t", index=True)
    unit_keys = sub_info["Treatment"] + "__" + sub_info["study"]
    contrasts = sub_info.assign(unit_id=unit_keys, retained=unit_keys.isin(meta_df.index))
    positions = {contrast: i for i, contrast in enumerate(hdr)}
    contrasts["archive_column_0based"] = [positions[k] for k in contrasts.index]
    contrasts.index.name = "source_contrast"
    contrasts[["unit_id", "retained", "archive_column_0based"]].to_csv(axis / "source_contrasts.tsv", sep="\t")
    return ligands, meta_df, unit_df


def load_nichenet(ligands, genes):
    print("[2/4] Loading NicheNet v2 ligand-target matrix for the 25 ligands ...")
    hgnc_needed = {LIGAND_TO_HGNC[l] for l in ligands if l in LIGAND_TO_HGNC}
    with gzip.open(NICHENET_PATH, "rt", encoding="utf-8") as f:
        nh = f.readline().rstrip("\n").split("\t")
    avail = [c for c in nh[1:] if c in hgnc_needed]
    nn = pd.read_csv(NICHENET_PATH, sep="\t", usecols=[nh[0], *avail], index_col=0)
    # Reindex to ligands and genes
    out = pd.DataFrame(index=genes, columns=ligands, dtype=float)
    for l in ligands:
        sym = LIGAND_TO_HGNC.get(l)
        if sym in nn.columns:
            out[l] = nn[sym].reindex(genes).fillna(0.0).values
        else:
            out[l] = np.nan
    covered = int(out.notna().all(axis=0).sum())
    print(f"  NicheNet v2 covers {covered}/{len(ligands)} benchmark ligands")
    return out


def run_loso_benchmarks(ligands, meta_df, unit_df, nn_mat):
    print("[3/4] Running strict Leave-One-Study-Out benchmarks across all study units ...")
    genes = np.array(sorted(unit_df.index.tolist()))
    unit_df = unit_df.loc[genes]
    nn_mat = nn_mat.loc[genes]

    # Deterministic 50/50 disjoint gene split (sorted parity -> zero data leakage)
    idx_all = np.arange(len(genes))
    ii = (idx_all % 2) == 0
    ee = ~ii
    n_inf, n_eval = int(ii.sum()), int(ee.sum())
    print(f"  Disjoint gene split: |I| = {n_inf}, |E| = {n_eval}")

    K = len(ligands)
    lig_to_idx = {l: j for j, l in enumerate(ligands)}
    Y = unit_df.values  # G x U
    U = Y.shape[1]

    # Precompute ligand sums & counts for O(1) leave-one-study-out Q^(-s) construction!
    lig_sums = np.zeros((len(genes), K), dtype=float)
    lig_cnts = np.zeros(K, dtype=int)
    for j, l in enumerate(ligands):
        cols = np.where(meta_df["ligand"].values == l)[0]
        lig_sums[:, j] = Y[:, cols].sum(axis=1)
        lig_cnts[j] = len(cols)

    # Precompute NicheNet z-scored inference vectors for correlation-based ligand activity ranking
    nn_inf = nn_mat.values[ii]  # n_inf x K
    nn_valid = np.all(np.isfinite(nn_inf), axis=0)
    nn_inf_z = np.zeros_like(nn_inf)
    for j in range(K):
        if nn_valid[j]:
            v = nn_inf[:, j]
            sd = v.std()
            nn_inf_z[:, j] = (v - v.mean()) / (sd if sd > 1e-12 else 1.0)

    # Deterministic permutation for structure-matched gene-shuffled negative control
    rng = np.random.default_rng(20261209)
    perm_e = rng.permutation(n_eval)

    # Precompute cell-type groups per ligand for Benchmark 1B
    cell_groups = {}
    for (lig, cell), g in meta_df.groupby(["ligand", "cell"]):
        cell_groups[(lig, cell)] = [meta_df.index.get_loc(u) for u in g.index]

    taskA_rows = []
    solver_rows = []
    context_rows = []

    for u_idx, (uid, row) in enumerate(meta_df.iterrows()):
        lig = row["ligand"]
        study = row["study"]
        cell = row["cell"]
        j_true = lig_to_idx[lig]
        y_u = Y[:, u_idx]
        y_i = y_u[ii]
        y_e = y_u[ee]

        # Build exact leave-one-study-out Q^(-s): strictly exclude ALL columns from same study!
        same_study_mask = (meta_df["study"].values == study)
        Q = np.empty((len(genes), K), dtype=float)
        for j, l in enumerate(ligands):
            excl = same_study_mask & (meta_df["ligand"].values == l)
            n_excl = int(excl.sum())
            if n_excl == 0:
                Q[:, j] = lig_sums[:, j] / lig_cnts[j]
            else:
                denom = lig_cnts[j] - n_excl
                Q[:, j] = (lig_sums[:, j] - Y[:, excl].sum(axis=1)) / denom

        # --- Benchmark 1A-i: Task A (Fixed-reference transfer, zero query tuning) ---
        q_true_e = Q[ee, j_true]
        q_shuf_e = q_true_e[perm_e]
        j_wrong = (j_true + 1 + (u_idx % (K - 1))) % K
        q_wrong_e = Q[ee, j_wrong]

        mse_zero = float(np.mean(y_e ** 2))
        mse_fixed = float(np.mean((y_e - q_true_e) ** 2))
        mse_shuf = float(np.mean((y_e - q_shuf_e) ** 2))
        mse_wrong = float(np.mean((y_e - q_wrong_e) ** 2))
        r_fixed = pearson_r(y_e, q_true_e)
        r_wrong = pearson_r(y_e, q_wrong_e)

        taskA_rows.append(dict(
            unit_id=uid, ligand=lig, study=study, cell=cell,
            mse_zero=mse_zero, mse_fixed=mse_fixed, mse_shuffled=mse_shuf, mse_wrong_ligand=mse_wrong,
            delta_vs_zero=mse_fixed - mse_zero,
            delta_vs_shuffled=mse_fixed - mse_shuf,
            delta_vs_wrong=mse_fixed - mse_wrong,
            r_fixed=r_fixed, r_wrong=r_wrong,
        ))

        # --- Benchmark 1A-ii: Task B (25-ligand open-pool solver & ligand recovery benchmark) ---
        X = Q[ii]  # n_inf x K
        F = Q[ee]  # n_eval x K
        Gram = X.T @ X
        cs = np.diag(Gram)
        rhs = X.T @ y_i
        pen = 0.05 * cs.mean()

        # 1. Independent (marginal projection)
        b_ind = rhs / np.maximum(cs, 1e-12)
        # 2. Joint OLS (unpenalized multivariate linear regression)
        b_ols = np.linalg.lstsq(X, y_i, rcond=None)[0]
        # 3. Ridge (L2 matched penalty 0.05 * mean diag)
        b_ridge = np.linalg.solve(Gram + pen * np.eye(K), rhs)
        # 4. Full PICN (NNLS + matched L2 ridge, identical to openpool.py)
        tri = np.linalg.cholesky(Gram + pen * np.eye(K)).T
        rhs2 = np.linalg.solve(tri.T, rhs)
        b_full = nnls(tri, rhs2)[0]
        # 5. LASSO (L1 regularized linear solver, matching Lignature multi-ligand family)
        lasso = Lasso(alpha=0.005, fit_intercept=False, max_iter=2000)
        lasso.fit(X, y_i)
        b_lasso = lasso.coef_
        # 6. Elastic Net (L1 + L2, matching Lignature Elastic Net option)
        enet = ElasticNet(alpha=0.01, l1_ratio=0.5, fit_intercept=False, max_iter=2000)
        enet.fit(X, y_i)
        b_enet = enet.coef_

        # 7. NicheNet v2 (correlation between query I-gene log2FC and NicheNet ligand-target potential)
        yi_sd = y_i.std()
        yi_z = (y_i - y_i.mean()) / (yi_sd if yi_sd > 1e-12 else 1.0)
        nn_scores = (nn_inf_z.T @ yi_z) / n_inf  # Pearson correlation on I genes
        nn_scores[~nn_valid] = -np.inf

        mask_true = np.zeros(K, dtype=int)
        mask_true[j_true] = 1

        # Helper to compute ranking metrics
        def rank_metrics(scores):
            order = np.argsort(-scores)
            rank_pos = int(np.where(order == j_true)[0][0]) + 1
            top1 = 1.0 if rank_pos == 1 else 0.0
            top3 = 1.0 if rank_pos <= 3 else 0.0
            mrr = 1.0 / rank_pos
            finite_scores = np.where(np.isfinite(scores), scores, np.nanmin(scores[np.isfinite(scores)]) - 1.0)
            auc = float(roc_auc_score(mask_true, finite_scores))
            return rank_pos, top1, top3, mrr, auc

        solvers = [
            ("Independent", b_ind, True),
            ("Joint_OLS", b_ols, True),
            ("Ridge", b_ridge, True),
            ("LASSO", b_lasso, True),
            ("ElasticNet", b_enet, True),
            ("Full_NNLS_Ridge", b_full, True),
            ("NicheNet_v2", nn_scores, False),
        ]
        for sname, beta, has_resp in solvers:
            rpos, top1, top3, mrr, auc = rank_metrics(beta)
            if has_resp:
                pred_e = F @ beta
                mse_e = float(np.mean((y_e - pred_e) ** 2))
                r_e = pearson_r(y_e, pred_e)
            else:
                mse_e = np.nan
                r_e = np.nan
            solver_rows.append(dict(
                unit_id=uid, ligand=lig, study=study, cell=cell,
                method=sname, mse_eval=mse_e, delta_vs_zero=(mse_e - mse_zero) if has_resp else np.nan,
                r_eval=r_e, rank_true=rpos, top1=top1, top3=top3, mrr=mrr, auroc=auc,
            ))

        # --- Benchmark 1B: Cell-type Context Matching vs Multi-Study Pooling ---
        # Eligible whenever >=1 OTHER independent study exists for (ligand, same_cell)
        # AND >=1 OTHER independent study exists for (ligand, diff_cell)
        same_cell_idx = [
            idx for idx in cell_groups.get((lig, cell), [])
            if meta_df.iloc[idx]["study"] != study
        ]
        diff_cell_idx = [
            idx for idx in np.where((meta_df["ligand"].values == lig) & (meta_df["study"].values != study))[0]
            if meta_df.iloc[idx]["cell"] != cell
        ]
        if len(same_cell_idx) >= 1 and len(diff_cell_idx) >= 1:
            q_same = Y[:, same_cell_idx].mean(axis=1)
            q_diff = Y[:, diff_cell_idx].mean(axis=1)
            q_pool = Q[:, j_true]
            q_shrink = 0.5 * q_same + 0.5 * q_pool

            for ref_name, qv in [
                ("Same_cell_Q", q_same),
                ("Shrinkage_50_50", q_shrink),
                ("Pooled_Q", q_pool),
                ("Different_cell_Q", q_diff),
            ]:
                # Task A: Fixed-Q
                mse_a = float(np.mean((y_e - qv[ee]) ** 2))
                r_a = pearson_r(y_e, qv[ee])
                # Task B: Single-ligand conditional OLS (scale qv on I, predict E)
                denom_i = float(qv[ii] @ qv[ii])
                b_cond = float((qv[ii] @ y_i) / denom_i) if denom_i > 1e-12 else 0.0
                mse_b = float(np.mean((y_e - b_cond * qv[ee]) ** 2))
                context_rows.append(dict(
                    unit_id=uid, ligand=lig, study=study, cell=cell,
                    n_same_studies=len(same_cell_idx), n_diff_studies=len(diff_cell_idx),
                    reference=ref_name,
                    mse_zero=mse_zero,
                    mse_fixed=mse_a, delta_fixed_vs_zero=mse_a - mse_zero, r_fixed=r_a,
                    mse_cond_ols=mse_b, delta_cond_vs_zero=mse_b - mse_zero,
                ))

    tA = pd.DataFrame(taskA_rows)
    tS = pd.DataFrame(solver_rows)
    tC = pd.DataFrame(context_rows)

    tA.to_csv(OUT_DIR / "loso_taskA_units.tsv", sep="\t", index=False)
    tS.to_csv(OUT_DIR / "loso_solvers_units.tsv", sep="\t", index=False)
    tC.to_csv(OUT_DIR / "loso_context_units.tsv", sep="\t", index=False)

    # Summarize Task A overall and per-ligand
    ta_lig = []
    for lig, g in tA.groupby("ligand"):
        lo_z, hi_z = bootstrap_ci(g["delta_vs_zero"])
        lo_s, hi_s = bootstrap_ci(g["delta_vs_shuffled"])
        lo_w, hi_w = bootstrap_ci(g["delta_vs_wrong"])
        ta_lig.append(dict(
            ligand=lig, n_studies=len(g),
            mean_mse_zero=g["mse_zero"].mean(), mean_mse_fixed=g["mse_fixed"].mean(),
            delta_vs_zero=g["delta_vs_zero"].mean(), lo_zero=lo_z, hi_zero=hi_z,
            delta_vs_shuffled=g["delta_vs_shuffled"].mean(), lo_shuf=lo_s, hi_shuf=hi_s,
            delta_vs_wrong=g["delta_vs_wrong"].mean(), lo_wrong=lo_w, hi_wrong=hi_w,
            median_r_fixed=g["r_fixed"].median(), median_r_wrong=g["r_wrong"].median(),
            frac_beats_zero=float((g["delta_vs_zero"] < 0).mean()),
            frac_beats_wrong=float((g["delta_vs_wrong"] < 0).mean()),
        ))
    ta_lig_df = pd.DataFrame(ta_lig).sort_values("delta_vs_zero")
    ta_lig_df.to_csv(OUT_DIR / "loso_taskA_by_ligand.tsv", sep="\t", index=False)

    # Overall Task A
    print("\n=== LOSO TASK A OVERALL (all study units) ===")
    print(f"  N study units = {len(tA)} across {tA['ligand'].nunique()} ligands")
    for col, lbl in [("delta_vs_zero", "Fixed Q - Zero"), ("delta_vs_shuffled", "Fixed Q - Shuffled"), ("delta_vs_wrong", "Fixed Q - Wrong ligand")]:
        lo, hi = bootstrap_ci(tA[col])
        frac = float((tA[col] < 0).mean())
        print(f"  {lbl:24s}: mean dMSE = {tA[col].mean():+.5f}, 95% CI [{lo:+.5f}, {hi:+.5f}], wins {frac*100:.1f}%")
    print(f"  Median Pearson r on E: Fixed Q = {tA['r_fixed'].median():.3f} vs Wrong ligand = {tA['r_wrong'].median():.3f}")

    # Summarize Solvers
    sol_sum = []
    for m, g in tS.groupby("method"):
        lo_m, hi_m = bootstrap_ci(g["mse_eval"]) if g["mse_eval"].notna().any() else (np.nan, np.nan)
        lo_dz, hi_dz = bootstrap_ci(g["delta_vs_zero"]) if g["delta_vs_zero"].notna().any() else (np.nan, np.nan)
        lo_mrr, hi_mrr = bootstrap_ci(g["mrr"])
        sol_sum.append(dict(
            method=m, n_units=len(g),
            mean_mse=g["mse_eval"].mean(), lo_mse=lo_m, hi_mse=hi_m,
            mean_delta_vs_zero=g["delta_vs_zero"].mean(), lo_dz=lo_dz, hi_dz=hi_dz,
            median_r=g["r_eval"].median(),
            top1=g["top1"].mean(), top3=g["top3"].mean(),
            mrr=g["mrr"].mean(), lo_mrr=lo_mrr, hi_mrr=hi_mrr,
            auroc=g["auroc"].mean(),
        ))
    sol_df = pd.DataFrame(sol_sum).sort_values("mrr", ascending=False)
    sol_df.to_csv(OUT_DIR / "loso_solvers_summary.tsv", sep="\t", index=False)
    print("\n=== LOSO 25-LIGAND SOLVER & METHOD SUMMARY ===")
    print(sol_df[["method", "mean_mse", "mean_delta_vs_zero", "median_r", "top1", "top3", "mrr", "auroc"]].to_string(index=False))

    # Summarize Context Matching (Benchmark 1B)
    ctx_sum = []
    piv_a = tC.pivot(index="unit_id", columns="reference", values="mse_fixed")
    piv_b = tC.pivot(index="unit_id", columns="reference", values="mse_cond_ols")
    for ref in ["Same_cell_Q", "Shrinkage_50_50", "Pooled_Q", "Different_cell_Q"]:
        g = tC[tC["reference"] == ref]
        diff_vs_diff_a = piv_a[ref] - piv_a["Different_cell_Q"]
        diff_vs_pool_a = piv_a[ref] - piv_a["Pooled_Q"]
        lo_da, hi_da = bootstrap_ci(diff_vs_diff_a)
        lo_pa, hi_pa = bootstrap_ci(diff_vs_pool_a)
        diff_vs_diff_b = piv_b[ref] - piv_b["Different_cell_Q"]
        lo_db, hi_db = bootstrap_ci(diff_vs_diff_b)
        ctx_sum.append(dict(
            reference=ref, n_units=len(g), n_ligands=g["ligand"].nunique(),
            mean_mse_fixed=g["mse_fixed"].mean(),
            mean_r_fixed=g["r_fixed"].median(),
            delta_fixed_vs_diffcell=diff_vs_diff_a.mean(), lo_diff_a=lo_da, hi_diff_a=hi_da,
            delta_fixed_vs_pooled=diff_vs_pool_a.mean(), lo_pool_a=lo_pa, hi_pool_a=hi_pa,
            mean_mse_cond_ols=g["mse_cond_ols"].mean(),
            delta_cond_vs_diffcell=diff_vs_diff_b.mean(), lo_diff_b=lo_db, hi_diff_b=hi_db,
        ))
    ctx_df = pd.DataFrame(ctx_sum)
    ctx_df.to_csv(OUT_DIR / "loso_context_summary.tsv", sep="\t", index=False)
    print(f"\n=== LOSO CELL-TYPE CONTEXT BENCHMARK ({len(piv_a)} study units across {tC['ligand'].nunique()} ligands) ===")
    print(ctx_df[["reference", "mean_mse_fixed", "delta_fixed_vs_diffcell", "delta_fixed_vs_pooled", "mean_r_fixed", "mean_mse_cond_ols"]].to_string(index=False))

    # Stratify context benchmark by n_same_studies (1 vs 2-3 vs >=4) to directly reveal bias-variance!
    tC["n_same_bin"] = pd.cut(tC["n_same_studies"], bins=[0, 1, 3, 1000], labels=["n_same=1", "n_same=2-3", "n_same>=4"])
    bin_rows = []
    for bname, gbin in tC.groupby("n_same_bin", observed=False):
        pa = gbin.pivot(index="unit_id", columns="reference", values="mse_fixed")
        if len(pa) < 2:
            continue
        for ref in ["Same_cell_Q", "Shrinkage_50_50", "Pooled_Q", "Different_cell_Q"]:
            d_pool = pa[ref] - pa["Pooled_Q"]
            d_diff = pa[ref] - pa["Different_cell_Q"]
            lo_p, hi_p = bootstrap_ci(d_pool)
            lo_d, hi_d = bootstrap_ci(d_diff)
            bin_rows.append(dict(
                n_same_bin=str(bname), n_units=len(pa), reference=ref,
                mean_mse_fixed=pa[ref].mean(),
                delta_vs_pooled=d_pool.mean(), lo_pool=lo_p, hi_pool=hi_p,
                delta_vs_diffcell=d_diff.mean(), lo_diff=lo_d, hi_diff=hi_d,
            ))
    bin_df = pd.DataFrame(bin_rows)
    bin_df.to_csv(OUT_DIR / "loso_context_by_nsame.tsv", sep="\t", index=False)
    print("\n=== CONTEXT BIAS-VARIANCE BY n_same_studies ===")
    print(bin_df[["n_same_bin", "n_units", "reference", "mean_mse_fixed", "delta_vs_pooled", "delta_vs_diffcell"]].to_string(index=False))


def run_scalability_benchmark():
    print("\n[4/4] Running computational scalability benchmark (runtime & peak memory) ...")
    rng = np.random.default_rng(42)
    rows = []

    def time_solver(name, fn, repeats=3):
        times = []
        peaks = []
        for _ in range(repeats):
            tracemalloc.start()
            t0 = time.perf_counter()
            fn()
            dt = (time.perf_counter() - t0) * 1000.0
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            times.append(dt)
            peaks.append(peak / (1024.0 * 1024.0))
        return float(np.median(times)), float(np.median(peaks))

    def bench_grid(axis_name, G, K, N_q=20):
        X = rng.normal(size=(G, K))
        Y = rng.normal(size=(G, N_q))
        Gram = X.T @ X
        cs = np.diag(Gram)
        pen = 0.05 * cs.mean()

        def f_ind():
            rhs = X.T @ Y
            return rhs / np.maximum(cs[:, None], 1e-12)

        def f_ols():
            return np.linalg.lstsq(X, Y, rcond=None)[0]

        def f_ridge():
            G_mat = X.T @ X
            p = 0.05 * np.diag(G_mat).mean()
            return np.linalg.solve(G_mat + p * np.eye(K), X.T @ Y)

        def f_full():
            G_mat = X.T @ X
            p = 0.05 * np.diag(G_mat).mean()
            tri = np.linalg.cholesky(G_mat + p * np.eye(K)).T
            rhs2 = np.linalg.solve(tri.T, X.T @ Y)
            return np.stack([nnls(tri, b)[0] for b in rhs2.T], axis=1)

        def f_lasso():
            m = Lasso(alpha=0.05, fit_intercept=False, max_iter=1000)
            m.fit(X, Y)
            return m.coef_.T

        def f_enet():
            m = ElasticNet(alpha=0.05, l1_ratio=0.5, fit_intercept=False, max_iter=1000)
            m.fit(X, Y)
            return m.coef_.T

        for sname, fn in [
            ("Independent", f_ind),
            ("Joint_OLS", f_ols),
            ("Ridge", f_ridge),
            ("Full_NNLS_Ridge", f_full),
            ("LASSO", f_lasso),
            ("ElasticNet", f_enet),
        ]:
            ms, mb = time_solver(sname, fn, repeats=3)
            rows.append(dict(sweep=axis_name, G=G, K=K, N_queries=N_q, method=sname, runtime_ms=ms, peak_mb=mb))

    for K in [5, 10, 25, 50, 100, 200, 400]:
        bench_grid("sweep_K", G=5000, K=K, N_q=20)
    for G in [500, 1000, 2500, 5000, 10000, 17500]:
        bench_grid("sweep_G", G=G, K=30, N_q=20)

    sc_df = pd.DataFrame(rows)
    sc_df.to_csv(OUT_DIR / "scalability_benchmark.tsv", sep="\t", index=False)
    print(sc_df[sc_df["K"].isin([25, 200, 400]) & (sc_df["sweep"] == "sweep_K")].to_string(index=False))


if __name__ == "__main__":
    ligands, meta_df, unit_df = load_corpus()
    nn_mat = load_nichenet(ligands, unit_df.index)
    run_loso_benchmarks(ligands, meta_df, unit_df, nn_mat)
    run_scalability_benchmark()
    print("\nDONE! All LOSO & scalability benchmark tables saved to:", OUT_DIR)
