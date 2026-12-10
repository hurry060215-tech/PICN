# Verification status

The currently packaged code has two distinct verification levels.

**Passed:** the installed `picn` and `picn_core` modules import from an isolated installation; the signed/fixed example and response regression tests pass. The submission's default solver is Ridge (`ridge_scale=0.05`). OLS and nonnegative Ridge have explicit method names.

**Open discrepancy:** a replay of the primary LOSO cohort construction using the archived inputs whose hashes are in [public_inputs.tsv](public_inputs.tsv) does not recreate the frozen manuscript denominator. The submitted results describe 736 ligand–study units, 23 ligands and 4,038 evaluation genes. The current loader produced 722 units, 22 ligands and 4,044 evaluation genes (8,089 before partition). The fixed-mask audit then stopped on its original 4,038-gene assertion. The manuscript QC function itself returned the latter dimensions across pandas 1.3.4, 2.3.3 and 3.0.1. A set difference identifies BMP2 units and four additional units absent in this replay; this locates the symptom, not its cause.

Use `python analysis/check_cohort.py` after preparing the public inputs to check the denominator before long runs. Until the production input/code provenance is reconciled, outputs from the current replay should not be presented as reproducing the manuscript's aggregate numerical results. The scientific thresholds and the audit assertion are preserved. No alternate cutoffs were fitted to match target counts.

**Original-layout analyses:** `cohort_sources/` preserves the measurement, within-donor selection, receptor holdout, external-reference comparison, native Lignature/CytoSig and evidence-extraction scripts. It is a source overlay for a copy of the corresponding prepared study workspace. Some studies require their original metadata locks, native resources, probe mappings, annotation, saved cohort inputs or upstream model outputs. It is not a complete raw-data repository. Renderer source and public accessions are provided; full regeneration of every submitted panel from this checkout has not been established.

The distribution uses Python's installed scientific stack for verification. The end-to-end masked-LOSO failure was observed on Python with pandas 2.3.3 and NumPy 1.26.4, with BLAS thread limits set to one.

