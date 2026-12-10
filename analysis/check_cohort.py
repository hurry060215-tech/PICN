"""Check the submission cohort identity before attempting full benchmarking."""
from run_loso_multiligand_benchmark import load_corpus

if __name__ == "__main__":
    ligands, metadata, values = load_corpus()
    actual = (len(ligands), len(metadata), metadata.study.nunique(), len(values), len(values) // 2)
    expected = (23, 736, 599, 8077, 4038)
    print("Ligands, ligand-study units, study IDs, genes, evaluation genes")
    print("Submission:", expected)
    print("Current inputs and loader:", actual)
    if actual != expected:
        raise SystemExit("Cohort differs from the submission. See analysis/REPRODUCIBILITY.md.")

