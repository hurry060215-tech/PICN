"""PRIES Figure 4d/e: equivalent coefficients for the released nine-channel model."""
import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from cohort_figures.archived_math import example_fit
from picn_core import virtual_intervention, workflow

DATA = Path(__file__).resolve().parent / "cohort_figures" / "geometry"
EDGE = "MG>MG|Tgfb1:Tgfbr1_Tgfbr2"
TOL = 1e-10


def main(output):
    output.mkdir(parents=True, exist_ok=False)
    with patch.object(workflow, "fit_multi_lr_model", wraps=workflow.fit_multi_lr_model) as call:
        fit = example_fit(DATA)
        design = call.call_args.args[0]
    assert fit["status"] == "FITTED" and design["noise_mode"] == "unknown"
    model = fit["model"]
    J = design["D"]
    N = model.null.to_numpy()
    weights = model.theta
    w = weights.to_numpy()
    labels = weights.index
    # The specified single-edge output has rows proportional to e_k.
    # Project the channel selector onto the complete fitted null space.
    selector = np.asarray(labels == EDGE, dtype=float)
    assert selector.sum() == 1 and N.shape == (9, 7)
    eta = N.T @ selector
    if np.linalg.norm(eta) <= TOL:
        raise ValueError("The selected single edge has no null-space component")
    eta /= np.linalg.norm(eta)
    direction = N @ eta
    w_alt = w + direction
    np.testing.assert_allclose(N.T @ N, np.eye(7), atol=TOL, rtol=0)
    np.testing.assert_allclose(np.linalg.norm(direction), 1., atol=TOL, rtol=0)
    y1, y2 = J @ w, J @ w_alt
    np.testing.assert_allclose(y1, y2, atol=TOL, rtol=0)
    assert np.isfinite(w_alt).all()
    coeffs = pd.DataFrame(dict(edge=labels, w=w, w_alt=w_alt, direction=direction))
    coeffs.to_csv(output / "coefficients.tsv", sep="\t", index=False)
    genes = model.Q1.index.to_numpy(dtype=str)
    contrasts = model.T.index.to_numpy(dtype=str)
    U = design["u"]
    assert design["background_rank"] == 0 and U.shape == (3, 3)
    # Convert the fitted-space vectors to case coordinates only after the equality check.
    J_orig = np.stack([np.kron(design["q"][:, k], (model.T @ model.A).values[:, k])
                       for k in range(len(labels))], axis=1)
    fit1 = (U @ y1.reshape((3, -1), order="F")).ravel(order="F")
    fit2 = (U @ y2.reshape((3, -1), order="F")).ravel(order="F")
    np.testing.assert_allclose(J_orig @ w, fit1, atol=TOL, rtol=0)
    np.testing.assert_allclose(J_orig @ w_alt, fit2, atol=TOL, rtol=0)
    np.testing.assert_allclose(fit["fit"]["fitted"], y1, atol=TOL, rtol=0)
    table = pd.DataFrame(dict(gene=np.repeat(genes, len(contrasts)),
                              contrast=np.tile(contrasts, len(genes)), Jw=fit1, Jw_alt=fit2,
                              fit_axis=np.tile(np.arange(1, 4), len(genes)),
                              projected_Jw=y1, projected_Jw_alt=y2))
    table.to_csv(output / "fitted.tsv", sep="\t", index=False)
    alt = replace(model, theta=weights + direction)
    matrices = dict(J=J, J_output=J_orig, A=model.A.to_numpy(), T=model.T.to_numpy(),
                    Q=design["q"], U=U, H=design["hr"], N=N, w=w, w_alt=w_alt, eta=eta,
                    genes=genes, contrasts=contrasts, edges=labels.to_numpy(dtype=str),
                    samples=model.A.index.to_numpy(dtype=str), observed=design["y"])
    rows = []
    for name, args in [
        ("MG_ligand", dict(kind="ligand", cell="MG", target="Tgfb1")),
        ("MG_receptor", dict(kind="receptor", cell="MG", target="Tgfbr2")),
        ("one_edge", dict(kind="edge", target=EDGE))
    ]:
        before = virtual_intervention(model, conditions=["MCAO"], **args)
        after = virtual_intervention(alt, conditions=["MCAO"], **args)
        L = before["delta_weights"].transpose(1, 0, 2).reshape(-1, len(labels))
        matrices["L_"+name] = L
        observed_change = before["delta_response"].to_numpy().ravel(order="F")
        np.testing.assert_allclose(L @ w, observed_change, atol=TOL, rtol=0)
        np.testing.assert_allclose(L @ w_alt, after["delta_response"].to_numpy().ravel(order="F"), atol=TOL, rtol=0)
        norms = np.linalg.norm(L, axis=1)
        gap = np.linalg.norm(L @ N, axis=1)
        relative = np.divide(gap, norms, where=norms>0, out=np.zeros_like(gap))
        rows.append(dict(selector=name, max_abs_output_difference=np.max(np.abs(L@w_alt-L@w)),
                         max_relative_null_projection=relative.max(),
                         identifiable=(gap<=TOL*norms).all(), n_covered=len(before["covered_edges"]),
                         max_baseline_difference=(after["baseline_prediction"]-before["baseline_prediction"]).abs().max().max()))
    pd.DataFrame(rows).to_csv(output / "interventions.tsv", sep="\t", index=False)
    np.savez_compressed(output / "design.npz", **matrices)
    geom = fit["fit"]["geometry"]
    summary = dict(max_abs_fit_difference=np.max(np.abs(y1-y2)), tolerance=TOL,
                   max_abs_case_difference=np.max(np.abs(fit1-fit2)), rank=int(geom["rank"]),
                   rank_tolerance=geom["tolerance"], n_null=N.shape[1], witness_norm=np.linalg.norm(direction),
                   rows=len(J), genes=len(genes), n_channels=J.shape[1], projected_design_norm=np.linalg.norm(J,2),
                   residual_norm=np.linalg.norm(design["y"]-y1), alt_residual_norm=np.linalg.norm(design["y"]-y2))
    pd.DataFrame([summary]).to_csv(output / "summary.tsv", sep="\t", index=False)
    record = dict(scope="unconstrained unpenalized signed channel fit, minimum-norm starting solution",
                  axis="Fortran order; contrast within gene; fitted.tsv Jw is mapped back through U; projected_Jw is the raw fit coordinate",
                  source_sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in DATA.iterdir()},
                  design_sha256=hashlib.sha256(J.tobytes(order="C")).hexdigest(),
                  singular_values=geom["singular"].tolist(), h_scale="sender TMM logCPM, unscaled",
                  intervention_scale="receiver TMM log2CPM; MCAO-only off_reference=0",
                  selection="fixed edge "+EDGE+"; eta = N.T e / ||N.T e||; unit coefficient displacement",
                  origin="GSE174574 tissue model with GSE179611.archs4 projected response; conditional scenario")
    (output / "provenance.json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    main(parser.parse_args().out)

