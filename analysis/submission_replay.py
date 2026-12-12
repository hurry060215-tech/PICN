"""Generate the ordered LOSO cohort, Fig. 2 and the submission summary in one clean output tree."""
import argparse
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
import run_loso_multiligand_benchmark as bench
import run_loso_cluster_and_observed_audit as audit
from paths import RESULTS, DATA_ROOT

HERE = Path(__file__).resolve().parent

def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(2**20), b""):
            h.update(b)
    return h.hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-only', action='store_true', help='Compute the PRIES numerical results without rendering legacy manuscript figures or tables.')
    parser.add_argument("--context", type=Path, default=HERE/"locks"/"table1_context.json")
    args = parser.parse_args()
    out = bench.OUT_DIR
    if any(out.iterdir()) or (RESULTS/"axes").exists():
        raise SystemExit("Choose an empty PICN_RESULTS directory; existing results are preserved.")
    data = lambda f: pd.read_csv(out/(f+".tsv"),sep="\t")
    signatures, meta, matrix = bench.load_corpus()
    assert (len(signatures),len(meta),meta.study.nunique(),len(matrix)) == (23,736,599,8077)
    axis_dir = RESULTS/"axes"
    for axis in axis_dir.glob("*.tsv"):
        lock = HERE/"locks"/axis.name
        if lock.exists():
            pd.testing.assert_frame_equal(pd.read_csv(lock,sep="\t"),pd.read_csv(axis,sep="\t"))
    bench.run_loso_benchmarks(signatures, meta, matrix, bench.load_nichenet(signatures,matrix.index))
    rows = audit.run_cluster_audit()
    audit.run_strict_single_factor_masked_4038_audit(rows)
    bench.run_scalability_benchmark()
    units = data("loso_solvers_units")
    per_lig = units.groupby(["ligand","method"]).agg(n_studies=("unit_id","count"),mean_mse=("mse_eval","mean"),
            median_r=("r_eval","median"),top1=("top1","mean"),top3=("top3","mean"),mrr=("mrr","mean"),auroc=("auroc","mean")).reset_index()
    per_lig.to_csv(out/"loso_solvers_by_ligand.tsv",sep="\t",index=False)
    paired = []
    for metric, tag, others in [("top1","Top-1",["Joint_OLS","NicheNet_v2","Independent","Full_NNLS_Ridge"]),
                                ("mrr","MRR",["Joint_OLS","NicheNet_v2"]),("mse_eval","MSE",["Joint_OLS","Independent","Full_NNLS_Ridge"])]:
        x=units.pivot(index=["unit_id","study","ligand"],columns="method",values=metric).reset_index()
        for method in others:
            x["delta"]=x.Ridge-x[method]
            d=audit.cluster_bootstrap_ci(x,"delta")
            label={"Joint_OLS":"OLS","NicheNet_v2":"NicheNet v2","Full_NNLS_Ridge":"NNLS+L2"}.get(method,method)
            paired.append(dict(group="LOSO_paired",comparison=f"LOSO {tag}: PICN - {label}",n_obs=d["n_units"],
                               n_clusters=d["n_studies"],mean=d["unit_mean"],ci_lo=d["unit_lo"],ci_hi=d["unit_hi"]))
    pair=pd.DataFrame(paired)
    pair.to_csv(out/"ismb_final_paired_stats.tsv",sep="\t",index=False)
    if not args.results_only:
        make_table(data,pair,per_lig,meta,args.context)
        subprocess.run(["Rscript","--vanilla",str(HERE/"figures/draw_figure2.R")],check=True)
        subprocess.run(["Rscript","--vanilla",str(HERE/"figures/draw_submission_s1.R")],check=True)
    objects=[p for p in RESULTS.rglob("*") if p.is_file()]
    inputs=[bench.INFO_PATH,bench.DIFF_PATH,bench.NICHENET_PATH]
    manifest=dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
        sklearn=sklearn.__version__,platform=platform.platform(),header_encoding="utf-8",
        input_sha256={p.relative_to(DATA_ROOT).as_posix():digest(p) for p in inputs},context_sha256=digest(args.context),
        outputs={p.relative_to(RESULTS).as_posix():digest(p) for p in sorted(objects)})
    (RESULTS/"run_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8")

def make_table(data,pair,per_lig,meta,context_path):
    """Non-LOSO rows use provenance-labelled frozen summary data; all LOSO cells are newly computed."""
    external=json.loads(context_path.read_text(encoding="utf-8"))["rows"]
    checks=data("loso_cluster_and_observed_audit").set_index(["section","comparison"])
    order=["vs Shuffled genes","vs Wrong ligand","vs Zero baseline"]
    def wins(section):
        return " / ".join(f'{100*checks.loc[(section,k),"win_unit"]:.1f}%' for k in order)
    context=data("loso_context_cluster_ci").query("reference=='Shrinkage_50_50'").set_index("stratum")
    a,b,overall=[context.loc[k] for k in ("n_same=2-3","n_same>=4","All")]
    avg=data("loso_solvers_summary").set_index("method").loc["Ridge"]
    macro=per_lig.query("method=='Ridge'").top1.mean()
    def diff(name):
        t=pair.loc[pair.comparison.eq("LOSO Top-1: PICN - "+name)].iloc[0]
        return f"{100*t['mean']:+.1f} pp [{100*t.ci_lo:+.1f}, {100*t.ci_hi:+.1f}]"
    cells=[external[0],
        [f"CytoSig LOSO ({len(meta)} units / {meta.study.nunique()} studies)","Zero-shot","LOSO pooled Q","PICN fixed","Win "+wins("TaskA_global"),"Shuffled / wrong / zero; masked-4,038: "+wins("TaskA_observed_fixed4038")],
        [f"Context ({int(overall.n_units)} units / {int(overall.n_studies)} studies)","Zero-shot","50:50 Q","Shrinkage",
         f"ΔMSE {a.delta_vs_pooled:+.4f} / {b.delta_vs_pooled:+.4f}",f"2–3 / ≥4 studies; overall {overall.delta_vs_pooled:+.5f}, CI [{overall.lo_pool_cl:+.5f}, {overall.hi_pool_cl:+.5f}]"],
        [f"{meta.ligand.nunique()} ligands ({len(meta)} units)","Deconvolution","LOSO pooled Q","PICN (Ridge)",
         f"Top-1 {100*avg.top1:.1f}% (macro {100*macro:.1f}%); MSE {avg.mean_mse:.4f}","vs OLS "+diff("OLS")+"; vs NicheNet "+diff("NicheNet v2")],
        *external[1:]]
    pd.DataFrame(cells,columns=["Benchmark / cohort","Task","Reference","Method","Primary metric","Comparator / uncertainty"]).to_csv(RESULTS/"Table1.tsv",sep="\t",index=False)
if __name__=="__main__":main()

