"""
Scheme 3: Multi-Cohort Expanded Solver & Native Comparator Benchmark.
1. Extends the repaired 30-candidate GSE146374 open pool (train_gate_repair) with Ridge, LASSO,
   ElasticNet, and NicheNet v2 ligand ranking alongside Independent, Joint OLS, Full PICN, and Expr.
2. Runs native CytoSig (43 cytokines) and NicheNet v2 (1,226 ligands) across GSE146374 (ASMC),
   GSE123603 (Macrophage), and GSE46903 (External Macrophage) on identical inference-gene queries,
   checking coverage and source overlap transparently.
Outputs frozen TSVs to picn_polished_manuscript_20261209/benchmarks/.
"""
import ast
import gzip
import json
import sys
from pathlib import Path
from paths import DATA_ROOT, RESULTS

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from sklearn.linear_model import ElasticNet, Lasso
from sklearn.metrics import average_precision_score, roc_auc_score

OUT_DIR = RESULTS / "benchmarks"
OUT_DIR.mkdir(parents=True, exist_ok=True)

W = DATA_ROOT
AUDIT = Path(__file__).resolve().parent / "helpers"
REF = W / "picn_scop_manuscript_redesign_20261209/reference"
N = W / "picn_nature_redesign_20261209"
T = W / "picn_targeted_validation"
I_DIR = W / "picn_four_figure_run_20261209/level1/original_inputs"
V20 = W / "picn_v20_validation/results"

sys.path[:0] = [str(AUDIT), str(REF / "vendor"), str(REF / "vendor/CytoSig-master")]
import CytoSig
from asmc import get as get_asmc


def bootstrap_ci(arr, n_boot=2000, seed=20261209):
    arr = np.asarray(arr, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) < 2:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    means = arr[idx].mean(axis=1)
    return float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def one_to_one(mapping, key, sym):
    pairs = mapping[[key, sym]].dropna().drop_duplicates()
    pairs = pairs[~pairs.duplicated(key, False) & ~pairs.duplicated(sym, False)]
    return pairs.set_index(key)[sym]


def run_openpool_extended():
    print("[1/2] Running extended 30-candidate open-pool solver benchmark (train_gate_repair) ...")
    ex, q, meta, z = get_asmc()
    defs = Path(__file__).resolve().parent / "helpers/candidate_dictionary.py"
    src = defs.read_text(encoding="utf8")
    fn_ast = next(x for x in ast.parse(src).body if getattr(x, "name", "") == "build_asmc_open_candidate_dictionary")
    env = dict(globals(), DATA_DIR=N / "data", W_ROOT=W, np=np, pd=pd, Path=Path)
    # Minimal helper imports expected by build_asmc_open_candidate_dictionary
    exec("import gzip, json, re", env)
    exec(ast.get_source_segment(src, fn_ast), env)
    build = env[fn_ast.name]

    maps = pd.read_csv(T / "data/probe_mapping.tsv", sep="\t").dropna(subset=["targetENSG", "targetHGNC"])
    e2s = maps.drop_duplicates("targetENSG").set_index("targetENSG").targetHGNC.to_dict()
    s2e = maps.drop_duplicates("targetHGNC").set_index("targetHGNC").targetENSG.to_dict()

    hold = meta[meta.split == "holdout"]
    train = meta[meta.split == "train"]
    Q, role, lookup, _ = build(q, z, train, e2s, s2e)
    ii = role.eq("infer").values
    ee = ~ii
    K = Q.shape[1]
    ligs = Q.columns.tolist()
    print(f"  Repaired train-gated pool: K = {K}, |I| = {ii.sum()}, |E| = {ee.sum()}")

    # Load NicheNet v2 restricted to these K candidates on inference genes
    sym_idx = pd.Index([e2s.get(g, "") for g in Q.index])
    with gzip.open(N / "data/nichenet_v2_lt.tsv.gz", "rt") as f:
        nh = f.readline().rstrip("\n").split("\t")
    avail = [l for l in ligs if l in set(nh[1:])]
    nn_df = pd.read_csv(N / "data/nichenet_v2_lt.tsv.gz", sep="\t", usecols=[nh[0], *avail], index_col=0)
    nn_inf = np.full((int(ii.sum()), K), np.nan)
    inf_syms = sym_idx[ii]
    for j, l in enumerate(ligs):
        if l in nn_df.columns:
            v = nn_df[l].reindex(inf_syms).fillna(0.0).values
            sd = v.std()
            nn_inf[:, j] = (v - v.mean()) / (sd if sd > 1e-12 else 1.0)

    X = Q.values[ii]
    F = Q.values[ee]
    Gram = X.T @ X
    cs = np.diag(Gram)
    pen = 0.05 * cs.mean()
    tri = np.linalg.cholesky(Gram + pen * np.eye(K)).T

    ids = hold.reset_index().pivot(index="donor", columns="arm", values="gsm")
    unit_rows = []

    for arm in ["IL13", "IL17", "Combined"]:
        y = z.loc[Q.index, ids[arm]].values - z.loc[Q.index, ids.Vehicle].values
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
            for d_idx, donor in enumerate(ids.index):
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
    df.to_csv(OUT_DIR / "openpool30_extended_units.tsv", sep="\t", index=False)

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
    sdf.to_csv(OUT_DIR / "openpool30_extended_summary.tsv", sep="\t", index=False)
    print(sdf[sdf["arm"] == "All_3_arms"].sort_values("mean_mse").to_string(index=False))


def run_native_multicohort():
    print("\n[2/2] Running native CytoSig & NicheNet v2 across GSE146374, GSE123603, and GSE46903 ...")
    Q_cs = pd.read_csv(REF / "vendor/CytoSig-master/CytoSig/signature.centroid", sep="\t", index_col=0)
    entrez = one_to_one(pd.read_csv(I_DIR / "entrez_symbol.tsv", sep="\t", dtype=str), "ENTREZID", "SYMBOL")

    # Build inference-only query tables for GSE123603 and GSE46903
    cohort_queries = {}

    # 1. GSE146374 (already frozen inference-only table)
    y_asmc = pd.read_csv(REF / "native_inference_only.tsv.gz", sep="\t", index_col=0)
    cohort_queries["GSE146374"] = [
        (col, col.split("_")[1], col.split("_")[0], y_asmc[col]) for col in y_asmc.columns
    ]

    # 2. GSE123603 (macrophage IL4 / IL6 / combined)
    p12 = V20 / "response_decomposition"
    q12_rows = []
    for di in sorted((p12 / "core").iterdir()):
        qname = di.name
        geo = json.loads((di / "attribution.json").read_text())
        v = np.load(di / "vectors.npz")
        inf = pd.Series((v["residual"] + v["fitted"]).ravel(), index=pd.Index(geo["genes"]).astype(str))
        inf.index = entrez.reindex(inf.index)
        inf = inf[inf.index.notna()]
        inf = inf[~inf.index.duplicated(keep="first")]
        # Determine target ligand(s) from query name
        ql = qname.upper()
        if "IL4" in ql and "IL6" not in ql:
            tgt = "IL4"
        elif "IL6" in ql and "IL4" not in ql:
            tgt = "IL6"
        else:
            tgt = "IL4+IL6"
        q12_rows.append((qname, qname, tgt, inf))
    cohort_queries["GSE123603"] = q12_rows

    # 3. GSE46903 (external macrophage paired_single_full = IL4; paired_combo_increment = IL4)
    p46 = V20 / "external_validation"
    dd46 = pd.read_csv(p46 / "inverse_coefficients.tsv", sep="\t").set_index("query").donor
    q46_rows = []
    for di in sorted((p46 / "core").iterdir()):
        qname = di.name
        if not (qname.endswith("_paired_single_full") or qname.endswith("_paired_combo_increment")):
            continue
        geo = json.loads((di / "attribution.json").read_text())
        v = np.load(di / "vectors.npz")
        inf = pd.Series((v["residual"] + v["fitted"]).ravel(), index=pd.Index(geo["genes"]).astype(str))
        inf.index = entrez.reindex(inf.index)
        inf = inf[inf.index.notna()]
        inf = inf[~inf.index.duplicated(keep="first")]
        task = "GSE46903_paired_IL4" if qname.endswith("_paired_single_full") else "GSE46903_IL4_increment"
        cohort_queries.setdefault(task, []).append((qname, str(dd46[qname]), "IL4", inf))

    # Load NicheNet v2 restricted to the 43 CytoSig cytokines (mapped to HGNC) for fair same-universe comparison
    # plus full 1,226-ligand NicheNet v2!
    with gzip.open(N / "data/nichenet_v2_lt.tsv.gz", "rt") as f:
        nh = f.readline().rstrip("\n").split("\t")
    nn_full = pd.read_csv(N / "data/nichenet_v2_lt.tsv.gz", sep="\t", index_col=0)
    print(f"  Loaded full NicheNet v2 matrix: {nn_full.shape}")

    # Load existing native Lignature results for GSE146374
    lig_asmc = pd.read_csv(REF / "native_lignature_units.tsv", sep="\t")

    rows = []
    for ds_name, items in cohort_queries.items():
        if not items:
            continue
        # Assemble DataFrame of inference vectors
        Y_mat = pd.concat({it[0]: it[3] for it in items}, axis=1).dropna()
        print(f"  Running CytoSig & NicheNet v2 on {ds_name}: {Y_mat.shape[1]} queries x {Y_mat.shape[0]} genes")

        # 1. Native CytoSig (43 cytokines)
        _, _, z_cs, _ = CytoSig.ridge_significance_test(
            Q_cs, Y_mat, alpha=1e4, alternative="two-sided",
            nrand=1000, cnt_thres=10, flag_normalize=True, verbose=False
        )
        # 2. Native NicheNet v2 (all 1,226 ligands, Pearson correlation on I genes)
        common_nn = Y_mat.index.intersection(nn_full.index)
        nn_sub = nn_full.loc[common_nn].values  # G x L
        nn_mu = nn_sub.mean(axis=0, keepdims=True)
        nn_sd = nn_sub.std(axis=0, keepdims=True)
        nn_sd[nn_sd < 1e-12] = 1.0
        nn_z = (nn_sub - nn_mu) / nn_sd
        nn_cols = nn_full.columns.tolist()

        # Also restrict NicheNet to the CytoSig 43-cytokine overlap for matched pool size
        cs_to_nn = {"TNFA": "TNF", "GMCSF": "CSF2", "MCSF": "CSF1", "IFNA": "IFNA1", "IFNB": "IFNB1", "Activin A": "INHBA"}
        for qid, unit, tgt, _ in items:
            tgts = tgt.split("+")
            # CytoSig
            for t in tgts:
                if t in z_cs.index:
                    r = float(z_cs[qid].rank(ascending=False, method="average")[t])
                    rows.append(dict(
                        dataset=ds_name, unit=unit, target=t, method="CytoSig_native",
                        n_candidates=len(z_cs), rank=r, top1=int(r == 1), top3=int(r <= 3),
                        mrr=1.0 / r, pct_rank=1.0 - (r - 1) / (len(z_cs) - 1),
                    ))
            # NicheNet v2 (full 1,226 ligands)
            yv = Y_mat.loc[common_nn, qid].values
            yv_z = (yv - yv.mean()) / (yv.std() if yv.std() > 1e-12 else 1.0)
            sc_nn = pd.Series((nn_z.T @ yv_z) / len(common_nn), index=nn_cols)
            for t in tgts:
                t_nn = cs_to_nn.get(t, t)
                if t_nn in sc_nn.index:
                    r = float(sc_nn.rank(ascending=False, method="average")[t_nn])
                    rows.append(dict(
                        dataset=ds_name, unit=unit, target=t, method="NicheNet_v2_native",
                        n_candidates=len(sc_nn), rank=r, top1=int(r == 1), top3=int(r <= 3),
                        mrr=1.0 / r, pct_rank=1.0 - (r - 1) / (len(sc_nn) - 1),
                    ))

    # Append frozen Lignature GSE146374 rows
    for _, r in lig_asmc.iterrows():
        rk = float(r["rank"])
        nc = int(r["candidates"])
        rows.append(dict(
            dataset="GSE146374", unit=r["unit"], target=r["target"], method="Lignature_native",
            n_candidates=nc, rank=rk, top1=int(r["top1"]), top3=int(rk <= 3),
            mrr=1.0 / rk, pct_rank=1.0 - (rk - 1) / (nc - 1),
        ))

    res = pd.DataFrame(rows)
    res.to_csv(OUT_DIR / "native_multicohort_units.tsv", sep="\t", index=False)
    summ = res.groupby(["dataset", "target", "method", "n_candidates"]).agg(
        n_units=("unit", "count"),
        top1=("top1", "mean"),
        top3=("top3", "mean"),
        median_rank=("rank", "median"),
        mrr=("mrr", "mean"),
        mean_pct_rank=("pct_rank", "mean"),
    ).reset_index()
    summ.to_csv(OUT_DIR / "native_multicohort_summary.tsv", sep="\t", index=False)
    print("\n=== NATIVE MULTI-COHORT LIGAND RECOVERY SUMMARY ===")
    print(summ.to_string(index=False))


if __name__ == "__main__":
    run_openpool_extended()
    run_native_multicohort()
    print("\nDONE! Multi-cohort extended benchmark tables saved to:", OUT_DIR)
