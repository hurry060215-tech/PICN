"""Export archived native-activity inputs at full candidate resolution (no gene-effect rescaling)."""
from pathlib import Path
import argparse, sys, json, gzip
import numpy as np
import pandas as pd

def one_to_one(mapping, key, sym):
    pairs = mapping[[key, sym]].dropna().drop_duplicates()
    pairs = pairs[~pairs.duplicated(key, False) & ~pairs.duplicated(sym, False)]
    return pairs.set_index(key)[sym]



def export(W,output):
    N=W/"picn_nature_redesign_20261209"
    REF=W/"picn_scop_manuscript_redesign_20261209/reference"
    I_DIR=W/"picn_four_figure_run_20261209/level1/original_inputs"
    V20=W/"picn_v20_validation/results"
    sys.path[:0]=[str(REF/"vendor"),str(REF/"vendor/CytoSig-master")]
    import CytoSig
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


    results = []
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

            yv=Y_mat.loc[common_nn,qid].to_numpy()
            sd=yv.std()
            yz=(yv-yv.mean())/(sd if sd>1e-12 else 1.)
            sc_nn=pd.Series(nn_z.T@yz/len(common_nn),index=nn_cols)
            for name, scores in [("CytoSig_native", z_cs[qid]), ("NicheNet_v2_native", sc_nn)]:
                for t in tgts:
                    lookup = cs_to_nn.get(t,t) if name == "NicheNet_v2_native" else t
                    if lookup not in scores.index:continue
                    results.append(pd.DataFrame(dict(dataset=ds_name,unit=unit,target=t,method=name,
                        candidate=scores.index,score=scores.to_numpy(),positive=scores.index==lookup)))
    original=pd.read_csv(REF/"native_lignature_ranking.tsv",sep="\t",dtype={"unit":str})
    original=original.rename(columns={"activity":"score"}).assign(dataset="GSE146374",method="Lignature_native")
    original["positive"]=original.candidate==original.target
    results.append(original[results[0].columns])
    pd.concat(results,ignore_index=True).to_csv(output,sep="\t",index=False,compression={"method":"gzip","mtime":0})

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("workspace",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();export(a.workspace.resolve(),a.output)
