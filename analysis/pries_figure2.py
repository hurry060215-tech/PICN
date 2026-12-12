"""Rebuild the main PRIES Figure 2 estimands over the fixed study-excluded corpus."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import pandas as pd
import numpy as np
from picn import display_name

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New result directory")
    parser.add_argument("--inputs", type=Path, default=HERE.parent/"inputs", help="Prepared public files")
    args = parser.parse_args()
    folder = args.out.resolve()
    if folder.exists() and any(folder.iterdir()):
        raise SystemExit("Select a new output directory to retain earlier runs")
    folder.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PICN_RESULTS=str(folder), PICN_DATA_ROOT=str(args.inputs.resolve()))
    subprocess.run([sys.executable, "-B", str(HERE/"prepare_loso_inputs.py")], env=env, check=True)
    subprocess.run([sys.executable, "-B", str(HERE/"submission_replay.py"), "--results-only"], env=env, check=True)
    def read(name):
        return pd.read_csv(folder/"benchmarks"/(name+".tsv"), sep="\t")
    units = read("loso_taskA_units")
    exclusions = units.groupby("study", sort=True).unit_id.agg(list)
    excluded = exclusions.rename("excluded_unit_id").explode().reset_index()
    excluded.to_csv(folder/"axes/study_exclusions.tsv", sep="\t", index=False)
    assert len(excluded) == len(units) and len(exclusions) == 599
    table = read("loso_solvers_summary")
    by_ligand = read("loso_solvers_by_ligand")
    table.insert(1, "display_name", table.method.map(display_name))
    table["macro_top1"] = table.method.map(by_ligand.groupby("method").top1.mean())
    table[["method", "display_name", "n_units", "mean_mse", "top1", "macro_top1", "mrr"]].to_csv(
        folder/"Figure2_solver_summary.tsv", sep="\t", index=False, na_rep="NA")
    print(table[["method", "display_name", "mean_mse", "top1", "macro_top1", "mrr"]].to_string(index=False))
    paired = read("ismb_final_paired_stats")
    paired["comparison"] = paired.comparison.str.replace("PICN -", "PRIES -", regex=False)
    paired.to_csv(folder/"Figure2_paired.tsv", sep="\t", index=False)
    print(paired.to_string(index=False))
    report = folder/"run_manifest.json"
    audit = json.loads(report.read_text(encoding="utf-8"))
    for name in ("Figure2_solver_summary.tsv", "Figure2_paired.tsv", "axes/study_exclusions.tsv"):
        audit["outputs"][name] = hashlib.sha256((folder/name).read_bytes()).hexdigest()
    audit["threads"] = {key: os.environ.get(key, "system default") for key in
                        ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")}
    audit["about"] = "Pooled references; query-conditioned Ridge is the primary solver. No scientific parameters selected during replay."
    report.write_text(json.dumps(audit, indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    main()

