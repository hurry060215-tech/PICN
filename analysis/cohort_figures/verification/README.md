# Clean-checkout acceptance · 2026-12-11

Reference: the current ISMB OUP submission figure PDFs in [the identity manifest](../submission_figure_identity.tsv). The three figure sources differ from earlier manuscript drafts. Fig. 2 and the numerical Table 1 pipeline were outside this run.

We tested the release on Windows using a new checkout, a new Python virtual environment without inherited site packages, an initially empty GEO cache and a dedicated R library. Four official NCBI files downloaded successfully and matched their SHA256. The R restore hydrated exact-version binaries from the installed Windows packages. All 31 lockfile packages resolved from the dedicated library. The test did not require a fresh source compilation of the R dependencies. Base R and the system Arial fonts were shared. Locale startup warnings on this host did not affect the final UTF-8 text checks.

| Figure | Recomputed numeric tables | Keyed rows | Largest absolute numeric difference from the submission tables |
|---|---:|---:|---:|
| 1 | 6 | 10,403 | 6.67e-16 or less |
| 3 | 6 | 1,123 | 5.97e-16 or less |
| 4 | 7 | 18,215 | 7.52e-13 or less |

Each compared row has its original donor, fold, gene, method, arm, or candidate key as appropriate. The checks cover every column, including defined/undefined metrics. Rows are table records, not independent biological replicates. We also rendered directly from the bundled panel data without GEO access. The two modes write separate outputs. The submitted PDFs and re-rendered PDFs had identical page dimensions and the same extracted text tokens in the same order (242, 261 and 237 tokens). PDFs/SVGs contain vector drawing and editable labels; the SVGs for Figs. 1 and 3 contain one small 1 × 300 pixel colorbar ramp each. PNG resolution was 600 dpi. Frozen jitter placement and device-dependent metadata need not reproduce the original file bytes.

- [Per-table comparisons and result mode output hashes](result_replay.json)
- [Figure-level PDF, SVG and PNG checks](figures.tsv)
- [Direct rendering output hashes](render_replay.json)
- [Commands and the per-panel evidence boundary](../README.md)

The release publishes upstream native activity scores, screened comparison designs, fixed tissue-model inputs and processed external effects. Recomputing scores, ranks, predictions and errors from the specified checkpoints does not independently repeat every assay preprocessing and native-method training stage. The six limma fits and ASMC training references, in contrast, were actually recomputed from the deposited non-normalized intensities.

