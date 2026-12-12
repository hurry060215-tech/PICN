# PRIES: predicting responses to interventions in extracellular signaling

**PRIES** — Predicting Responses to Interventions in Extracellular Signaling. Running title: *PRIES response prediction*. The package and repository keep their historical PICN names.

[Two tutorials, Figure 2 numerical benchmark and Figure 4 equivalent-fit reconstruction](analysis/PRIES.md).

## Install and run

**Submission benchmark reproduced.** A clean checkout and isolated Python environment recovered 736 ligand–study units from 599 studies, 23 ligands and 4,038 held-out genes. Twelve numerical tables matched the frozen production outputs, including per-unit values and rankings. [Reproduce Figure 2 and Table 1](analysis/REPRODUCIBILITY.md).

Use Python 3.10 or later. From a fresh checkout:

```sh
git clone https://github.com/hurry060215-tech/PICN.git
cd PICN
python -m pip install ".[tests]"
python examples/fixed_transfer.py
python examples/conditional_prediction.py
python -m pytest -q
```

The six-gene synthetic example predicts 0.4 and −1.0 at fixed amplitude. The conditional example reads four disjoint inference genes and predicts 0.29147 and −0.32178 on the two held-out genes. These examples run without R or network requests.

| Task | Python entry point | Query information |
|---|---|---|
| Fixed-reference transfer | `picn.transfer_response(q, amplitudes, evaluation_genes)` | Frozen, signed gene-by-signature matrix and prespecified coefficients |
| Query-conditioned prediction | `picn.fit_response(q, query_inference, evaluation_genes)` | Post-treatment responses of the query on disjoint inference genes |

Rows and columns are matched by gene and signature identifiers. The default in this manuscript version is joint Ridge, with a fixed penalty equal to 0.05 times the mean diagonal of the inference design's Gram matrix. Pass `method="ols"` for unpenalized joint least squares or `method="full_experimental"` for nonnegative Ridge. These options share the input data and return separate method labels. Prediction error and administered-ligand recovery are separate endpoints. A coefficient is conditional on the measured profiles and design.

**Archived figure layout:** [Replay Figures 1, 3 and 4](analysis/cohort_figures/README.md) from the pinned public inputs. Run `python analysis/cohort_figures/replay.py --mode results --out results/cohorts` in the documented environment, or use `--mode render` for the figure-ready tables.

## Repository map

- [Response fitting](src/picn/response_fit.py) and [regression tests](tests/test_response_fit.py).
- [Tissue modeling core](src/picn_core) contains dictionary matching, gene-response estimation via optional R backends, design construction, geometry, virtual intervention and output export. Its internal historical identifier is `2.0.0rc2`. Clone state is identified by the Git commit.
- [Analysis and figure reproduction](analysis/README.md) describes the leave-one-study-out benchmark, the fixed-gene masking sensitivity analysis, multicohort comparisons and the R figure scripts. External data and material-specific inputs are listed separately from the code.
- [Source provenance](analysis/source_manifest.tsv) records original and release SHA256 where the manuscript implementation was copied or adapted. Changes in the release copies concern file location, packaging and extraction of required helpers.

