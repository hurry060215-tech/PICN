"""
Submission-Ready Statistical Audit Script:
1. Exact study-level cluster bootstrap CIs across the 599 distinct study IDs (block resampling by study ID)
   for Task A, Context Strata, and 23-Ligand Solvers.
2. STRICT SINGLE-FACTOR FIXED-4,038 OBSERVED-GENE-ONLY AUDIT:
   Reproduces the EXACT 8,077 -> 4,038 evaluation gene set, EXACT 736 unit order, EXACT 23-ligand ordering,
   EXACT per-unit wrong_ligand pairing, and EXACT perm_e gene permutation from run_loso_multiligand_benchmark.py
   (asserted to match loso_taskA_units.tsv to <1e-12 when zero-filled!), and ONLY masks genuinely unobserved (NaN)
   entries instead of zero-imputing them.
3. Also retains the broader 4,349-gene observed-only cohort check as supplementary confirmation.
Saves frozen audit tables to picn_polished_manuscript_20261209/benchmarks/.
"""
import gzip
from pathlib import Path
from paths import DATA_ROOT, RESULTS
import numpy as np
import pandas as pd

W = DATA_ROOT
OUT = RESULTS / "benchmarks"
REF_DIR = W / "picn_scop_manuscript_redesign_20261209/reference"
INFO_PATH = W / "picn_four_figure_run_20261209/level1/original_inputs/diff.merge.info"
DIFF_PATH = REF_DIR / "diff.merge.gz"


def cluster_bootstrap_ci(df, value_col, cluster_col="study", n_boot=2000, seed=20261209):
    """Block bootstrap resampling distinct study IDs (cluster-robust 95% CI).
    Returns BOTH unit-weighted mean + cluster CI AND study-equal-weighted mean + cluster CI."""
    sub = df[[cluster_col, value_col]].dropna()
    grp = sub.groupby(cluster_col)[value_col].agg(["sum", "count", "mean"])
    sums = grp["sum"].values
    cnts = grp["count"].values
    means = grp["mean"].values
    n_cl = len(grp)

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_cl, size=(n_boot, n_cl))
    boot_unit = sums[idx].sum(axis=1) / cnts[idx].sum(axis=1)
    boot_study = means[idx].mean(axis=1)
    return dict(
        n_units=int(cnts.sum()),
        n_studies=int(n_cl),
        unit_mean=float(sums.sum() / cnts.sum()),
        unit_lo=float(np.quantile(boot_unit, 0.025)),
        unit_hi=float(np.quantile(boot_unit, 0.975)),
        study_mean=float(means.mean()),
        study_lo=float(np.quantile(boot_study, 0.025)),
        study_hi=float(np.quantile(boot_study, 0.975)),
    )


def run_cluster_audit():
    print("[1/3] Running study-clustered block bootstrap across distinct study IDs ...")
    ta = pd.read_csv(OUT / "loso_taskA_units.tsv", sep="\t")
    n_studies = ta["study"].nunique()
    multi = int((ta.groupby("study")["ligand"].nunique() > 1).sum())
    print(f"  LOSO Task A: {len(ta)} ligand x study units across {n_studies} distinct study IDs ({multi} multi-ligand studies)")

    rows = []
    for col, lbl in [
        ("delta_vs_zero", "vs Zero baseline"),
        ("delta_vs_wrong", "vs Wrong ligand"),
        ("delta_vs_shuffled", "vs Shuffled genes"),
    ]:
        res = cluster_bootstrap_ci(ta, col)
        win_unit = float((ta[col] < 0).mean())
        st_avg = ta.groupby("study")[col].mean()
        win_study = float((st_avg < 0).mean())
        rows.append(dict(section="TaskA_global", comparison=lbl, mode="global_4038_genes",
                         win_unit=win_unit, win_study=win_study, **res))

    tc = pd.read_csv(OUT / "loso_context_units.tsv", sep="\t")
    tc["n_same_bin"] = pd.cut(tc["n_same_studies"], bins=[0, 1, 3, 1000], labels=["n_same=1", "n_same=2-3", "n_same>=4"])
    ctx_rows = []
    for bname in ["All", "n_same=1", "n_same=2-3", "n_same>=4"]:
        g = tc if bname == "All" else tc[tc["n_same_bin"] == bname]
        piv = g.pivot(index=["unit_id", "study"], columns="reference", values="mse_fixed").reset_index()
        for ref in ["Same_cell_Q", "Shrinkage_50_50", "Pooled_Q", "Different_cell_Q"]:
            piv["diff_pool"] = piv[ref] - piv["Pooled_Q"]
            piv["diff_cross"] = piv[ref] - piv["Different_cell_Q"]
            r_p = cluster_bootstrap_ci(piv, "diff_pool")
            r_c = cluster_bootstrap_ci(piv, "diff_cross")
            ctx_rows.append(dict(
                stratum=bname, reference=ref,
                n_units=r_p["n_units"], n_studies=r_p["n_studies"],
                mean_mse=float(piv[ref].mean()),
                delta_vs_pooled=r_p["unit_mean"], lo_pool_cl=r_p["unit_lo"], hi_pool_cl=r_p["unit_hi"],
                delta_vs_cross=r_c["unit_mean"], lo_cross_cl=r_c["unit_lo"], hi_cross_cl=r_c["unit_hi"],
            ))
    pd.DataFrame(ctx_rows).to_csv(OUT / "loso_context_cluster_ci.tsv", sep="\t", index=False)

    ts = pd.read_csv(OUT / "loso_solvers_units.tsv", sep="\t")
    piv_s = ts.pivot(index=["unit_id", "study"], columns="method", values="mse_eval").reset_index()
    for m in ["Joint_OLS", "Ridge", "Full_NNLS_Ridge", "LASSO", "ElasticNet"]:
        piv_s["d"] = piv_s[m] - piv_s["Independent"]
        res = cluster_bootstrap_ci(piv_s, "d")
        rows.append(dict(section="Solver_vs_Indep", comparison=f"{m} - Independent", mode="global_4038_genes",
                         win_unit=float((piv_s["d"] < 0).mean()),
                         win_study=float((piv_s.groupby("study")["d"].mean() < 0).mean()), **res))
    return rows


def run_strict_single_factor_masked_4038_audit(summary_rows):
    """Exact single-factor missingness audit: locks the exact 4,038 E genes, 736 units,
    23-ligand order, j_wrong mapping, and perm_e permutation from the main LOSO benchmark,
    and ONLY masks genuinely unobserved (NaN) coordinates instead of filling with 0."""
    print("\n[2/3] Running STRICT SINGLE-FACTOR masked-4,038 observed-gene-only audit ...")
    info = pd.read_csv(INFO_PATH, sep="\t", index_col=0)
    info["study"] = info.index.to_series().str.extract(r"(GSE[0-9]+|E-[A-Z]+-[0-9]+|SRP[0-9]+)", expand=False)
    info = info.dropna(subset=["study", "Treatment"]).copy()

    # Exact step-by-step mirror of run_loso_multiligand_benchmark.py load_corpus()
    lig_counts = info.groupby("Treatment")["study"].nunique()
    ligands0 = sorted(lig_counts[lig_counts >= 10].index.tolist(), key=lambda l: (-lig_counts[l], l))
    sub_info = info[info["Treatment"].isin(ligands0)].copy()

    with gzip.open(DIFF_PATH, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
    names = ["symbol", *hdr]
    keep_cols = [c for c in sub_info.index if c in set(hdr)]
    sub_info = sub_info.loc[keep_cols].copy()

    mat = pd.read_csv(
        DIFF_PATH, sep="\t", skiprows=1, names=names,
        usecols=["symbol", *keep_cols], index_col="symbol"
    ).replace([np.inf, -np.inf], np.nan)

    unit_cols = {}
    unit_meta = []
    for (lig, study), g in sub_info.groupby(["Treatment", "study"]):
        uid = f"{lig}__{study}"
        unit_cols[uid] = mat[g.index].mean(axis=1)  # preserves NaN if all contrasts in study missed gene
        unit_meta.append(dict(unit_id=uid, ligand=lig, study=study))
    unit_df_raw = pd.DataFrame(unit_cols)
    meta_df = pd.DataFrame(unit_meta).set_index("unit_id")

    # EXACT gene universe from pre-QC corpus (8,077 genes!)
    finite_frac = np.isfinite(unit_df_raw.values).mean(axis=1)
    genes_pre = unit_df_raw.index[finite_frac >= 0.95]
    unit_df_8077 = unit_df_raw.loc[genes_pre].copy()

    # EXACT unit QC filter & ligand re-verification -> 736 units, 23 ligands ordered by (-vc[l], l)
    unit_finite = np.isfinite(unit_df_8077.values).mean(axis=0)
    keep_units = unit_df_8077.columns[unit_finite >= 0.95]
    meta_df = meta_df.loc[keep_units].copy()
    vc = meta_df.groupby("ligand")["study"].nunique()
    ligands = sorted(vc[vc >= 10].index.tolist(), key=lambda l: (-vc[l], l))
    meta_df = meta_df[meta_df["ligand"].isin(ligands)].copy()

    # EXACT sorted 8,077 genes -> exact 4,038 E genes!
    genes_sorted = sorted(unit_df_8077.index.tolist())
    unit_df_nan = unit_df_8077.loc[genes_sorted, meta_df.index].copy()  # preserves genuine NaNs!
    unit_df_z0 = unit_df_nan.fillna(0.0)  # zero-filled copy for machine-precision equivalence check!

    ee = (np.arange(len(genes_sorted)) % 2) == 1
    n_eval = int(ee.sum())
    assert n_eval == 4038, f"Expected 4038 eval genes, got {n_eval}"
    assert len(meta_df) == 736, f"Expected 736 units, got {len(meta_df)}"

    # Verify exact match to main loso_taskA_units.tsv when zero-filled!
    ta_orig = pd.read_csv(OUT / "loso_taskA_units.tsv", sep="\t")
    assert list(meta_df.index) == list(ta_orig["unit_id"]), "Unit order mismatch!"

    K = len(ligands)
    lig_to_idx = {l: j for j, l in enumerate(ligands)}
    Y_nan = unit_df_nan.values[ee]  # 4038 x 736 (with genuine NaNs!)
    Y_z0 = unit_df_z0.values[ee]    # 4038 x 736 (zero-filled!)
    missing_rate = float(np.isnan(Y_nan).mean())
    print(f"  Locked main evaluation set: {n_eval} genes x {Y_nan.shape[1]} units, genuine missing rate = {missing_rate*100:.3f}%")

    # Precompute sums & counts for BOTH zero-filled (verification) and nan-aware (strict single-factor)
    lig_sum_z0 = np.zeros((n_eval, K), dtype=float)
    lig_cnt_z0 = np.zeros(K, dtype=int)
    lig_sum_na = np.zeros((n_eval, K), dtype=float)
    lig_cnt_na = np.zeros((n_eval, K), dtype=float)
    for j, l in enumerate(ligands):
        cols = np.where(meta_df["ligand"].values == l)[0]
        lig_sum_z0[:, j] = Y_z0[:, cols].sum(axis=1)
        lig_cnt_z0[j] = len(cols)
        sub_y = Y_nan[:, cols]
        fin = np.isfinite(sub_y)
        lig_sum_na[:, j] = np.where(fin, sub_y, 0.0).sum(axis=1)
        lig_cnt_na[:, j] = fin.sum(axis=1)

    rng = np.random.default_rng(20261209)
    perm_e = rng.permutation(n_eval)

    # First verify <1e-12 match to main loso_taskA_units.tsv on zero-filled matrix!
    max_diff = 0.0
    strict_rows = []
    for u_idx, (uid, row) in enumerate(meta_df.iterrows()):
        lig = row["ligand"]
        study = row["study"]
        j_true = lig_to_idx[lig]
        j_wrong = (j_true + 1 + (u_idx % (K - 1))) % K
        same_s = (meta_df["study"].values == study)

        # --- Verification against main zero-filled loso_taskA_units.tsv ---
        def loso_z0(j):
            excl = same_s & (meta_df["ligand"].values == ligands[j])
            n_ex = int(excl.sum())
            if n_ex == 0:
                return lig_sum_z0[:, j] / lig_cnt_z0[j]
            return (lig_sum_z0[:, j] - Y_z0[:, excl].sum(axis=1)) / (lig_cnt_z0[j] - n_ex)

        qt0 = loso_z0(j_true)
        qw0 = loso_z0(j_wrong)
        qs0 = qt0[perm_e]
        y0 = Y_z0[:, u_idx]
        max_diff = max(
            max_diff,
            abs(float(np.mean((y0 - qt0) ** 2)) - float(ta_orig.loc[u_idx, "mse_fixed"])),
            abs(float(np.mean((y0 - qw0) ** 2)) - float(ta_orig.loc[u_idx, "mse_wrong_ligand"])),
            abs(float(np.mean((y0 - qs0) ** 2)) - float(ta_orig.loc[u_idx, "mse_shuffled"])),
        )

        # --- Strict single-factor masked-4,038 audit (NaN-aware LOSO means, mask unobserved query coordinates) ---
        def loso_na(j):
            excl = same_s & (meta_df["ligand"].values == ligands[j])
            if not excl.any():
                return np.divide(lig_sum_na[:, j], lig_cnt_na[:, j], out=np.full(n_eval, np.nan), where=lig_cnt_na[:, j] > 0)
            ex_y = Y_nan[:, excl]
            ex_fin = np.isfinite(ex_y)
            s_rem = lig_sum_na[:, j] - np.where(ex_fin, ex_y, 0.0).sum(axis=1)
            c_rem = lig_cnt_na[:, j] - ex_fin.sum(axis=1)
            return np.divide(s_rem, c_rem, out=np.full(n_eval, np.nan), where=c_rem > 0)

        y_na = Y_nan[:, u_idx]
        qt = loso_na(j_true)
        qw = loso_na(j_wrong)
        qs = qt[perm_e]

        valid = np.isfinite(y_na) & np.isfinite(qt) & np.isfinite(qw) & np.isfinite(qs)
        yv, qtv, qwv, qsv = y_na[valid], qt[valid], qw[valid], qs[valid]

        mse_z = float(np.mean(yv ** 2))
        mse_t = float(np.mean((yv - qtv) ** 2))
        mse_w = float(np.mean((yv - qwv) ** 2))
        mse_s = float(np.mean((yv - qsv) ** 2))
        rp = float(np.corrcoef(yv, qtv)[0, 1]) if yv.std() > 1e-12 and qtv.std() > 1e-12 else np.nan

        # Also score with the exact frozen zero-filled Q masked ONLY on query-observed coordinates!
        q_obs = np.isfinite(y_na)
        yv_q = y_na[q_obs]
        mse_z_q = float(np.mean(yv_q ** 2))
        mse_t_q = float(np.mean((yv_q - qt0[q_obs]) ** 2))
        mse_w_q = float(np.mean((yv_q - qw0[q_obs]) ** 2))
        mse_s_q = float(np.mean((yv_q - qs0[q_obs]) ** 2))

        strict_rows.append(dict(
            unit_id=uid, ligand=lig, study=study,
            n_obs_eval=int(valid.sum()), n_query_obs=int(q_obs.sum()),
            mse_zero=mse_z, mse_fixed=mse_t, mse_wrong=mse_w, mse_shuffled=mse_s,
            delta_vs_zero=mse_t - mse_z, delta_vs_wrong=mse_t - mse_w, delta_vs_shuffled=mse_t - mse_s,
            r_fixed=rp,
            delta_qmask_zero=mse_t_q - mse_z_q, delta_qmask_wrong=mse_t_q - mse_w_q, delta_qmask_shuffled=mse_t_q - mse_s_q,
        ))

    assert max_diff < 1e-12, f"Equivalence check failed: max_diff={max_diff}"
    print(f"  Verified zero-filled equivalence to main loso_taskA_units.tsv: max_abs_diff = {max_diff:.2e} (< 1e-12 OK!)")

    obs_df = pd.DataFrame(strict_rows)
    obs_df.to_csv(OUT / "loso_observed_fixed4038_units.tsv", sep="\t", index=False)

    print("  === STRICT SINGLE-FACTOR MASKED-4,038 AUDIT (NO ZERO IMPUTATION) ===")
    print(f"  Observed E genes per unit: median = {int(obs_df['n_obs_eval'].median())}, "
          f"min = {int(obs_df['n_obs_eval'].min())}, max = {int(obs_df['n_obs_eval'].max())} (all <= 4,038!)")
    for col, lbl in [
        ("delta_vs_zero", "vs Zero baseline"),
        ("delta_vs_wrong", "vs Wrong ligand"),
        ("delta_vs_shuffled", "vs Shuffled genes"),
    ]:
        res = cluster_bootstrap_ci(obs_df, col)
        win_u = float((obs_df[col] < 0).mean())
        win_s = float((obs_df.groupby("study")[col].mean() < 0).mean())
        summary_rows.append(dict(section="TaskA_observed_fixed4038", comparison=lbl, mode="masked_4038_genes",
                                 win_unit=win_u, win_study=win_s, **res))
        print(f"  {lbl:20s}: unit mean={res['unit_mean']:+.5f} [{res['unit_lo']:+.5f}, {res['unit_hi']:+.5f}] "
              f"(win {win_u*100:.1f}%) | study-avg={res['study_mean']:+.5f} (win {win_s*100:.1f}%)")
    print(f"  Median Pearson r (masked 4,038): {obs_df['r_fixed'].median():.4f}")

    # Query-only mask with frozen Q as extra confirmation
    for col, lbl in [
        ("delta_qmask_zero", "vs Zero baseline"),
        ("delta_qmask_wrong", "vs Wrong ligand"),
        ("delta_qmask_shuffled", "vs Shuffled genes"),
    ]:
        res = cluster_bootstrap_ci(obs_df, col)
        win_u = float((obs_df[col] < 0).mean())
        win_s = float((obs_df.groupby("study")[col].mean() < 0).mean())
        summary_rows.append(dict(section="TaskA_query_masked_4038", comparison=lbl, mode="query_masked_4038",
                                 win_unit=win_u, win_study=win_s, **res))

    # Also retain the broader cohort observed-only check if already computed
    broad_path = OUT / "loso_observed_genes_only_units.tsv"
    if broad_path.exists():
        bdf = pd.read_csv(broad_path, sep="\t")
        for col, lbl in [
            ("delta_vs_zero", "vs Zero baseline"),
            ("delta_vs_wrong", "vs Wrong ligand"),
            ("delta_vs_shuffled", "vs Shuffled genes"),
        ]:
            res = cluster_bootstrap_ci(bdf, col)
            win_u = float((bdf[col] < 0).mean())
            win_s = float((bdf.groupby("study")[col].mean() < 0).mean())
            summary_rows.append(dict(section="TaskA_observed_broad", comparison=lbl, mode="observed_broad_4349",
                                     win_unit=win_u, win_study=win_s, **res))

    pd.DataFrame(summary_rows).to_csv(OUT / "loso_cluster_and_observed_audit.tsv", sep="\t", index=False)


if __name__ == "__main__":
    rows = run_cluster_audit()
    run_strict_single_factor_masked_4038_audit(rows)
    print("\n[3/3] DONE! Exact single-factor masked-4,038 audit saved.")
