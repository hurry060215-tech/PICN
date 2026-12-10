"""Response transfer and query-conditioned fitting on a previously qualified, frozen Q."""
import numpy as np
import pandas as pd


def _rows(q, genes):
    if not isinstance(q, pd.DataFrame) or q.empty:
        raise ValueError("A nonempty gene-by-signature DataFrame is required")
    if not q.index.is_unique or not q.columns.is_unique or q.index.hasnans or q.columns.hasnans:
        raise ValueError("Q requires unique, nonmissing gene and signature IDs")
    genes = pd.Index(genes)
    if genes.empty or not genes.is_unique or genes.hasnans:
        raise ValueError("Expected nonempty unique gene IDs")
    missing = genes.difference(q.index)
    if len(missing):
        raise ValueError(f"Q is missing requested genes: {list(missing[:5])}")
    values = q.loc[genes].to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite values in requested Q rows")
    return values


def transfer_response(q, amplitudes, evaluation_genes):
    """Task A. Apply prespecified amplitudes without accepting a query response."""
    evaluation_genes = pd.Index(evaluation_genes)
    design = _rows(q, evaluation_genes)
    if not isinstance(amplitudes, pd.Series) or not amplitudes.index.is_unique or set(amplitudes.index) != set(q.columns):
        raise ValueError("Fixed amplitudes must be keyed to all signature IDs")
    beta = amplitudes.reindex(q.columns).astype(float)
    if not np.isfinite(beta).all():
        raise ValueError("Fixed amplitudes must be finite")
    return dict(task="A_fixed_transfer", method="fixed_amplitude", coefficients=beta,
                prediction=pd.Series(design @ beta.to_numpy(), index=evaluation_genes))


def fit_response(q, query_inference, evaluation_genes, *, method="ridge", ridge_scale=0.05):
    """Task B. Query-conditioned joint multi-ligand response deconvolution on inference genes
    predicting disjoint evaluation genes.

    Parameters
    ----------
    method : {"ridge", "ols", "full_experimental"}
        - "ridge" (default): scale-matched joint Ridge regression with closed-form penalty
          lambda = ridge_scale * mean(diag(X^T X)), matching the manuscript benchmark.
        - "ols": unpenalized joint no-intercept OLS (np.linalg.lstsq); non-identifiable
          evaluation predictions under rank deficiency are masked to NaN.
        - "full_experimental": historical nonnegative Ridge (NNLS + L2) with fixed ridge_scale.
    """
    if method not in ("ridge", "ols", "full_experimental"):
        raise ValueError("Response methods are ridge (default), ols, and full_experimental")
    if not isinstance(query_inference, pd.Series):
        raise ValueError("A query response Series indexed by inference gene IDs is required")
    x = _rows(q, query_inference.index)
    evaluation_genes = pd.Index(evaluation_genes)
    f = _rows(q, evaluation_genes)
    if len(query_inference.index.intersection(evaluation_genes)):
        raise ValueError("Inference genes overlap evaluation genes")
    y = query_inference.to_numpy(dtype=float)
    if not np.isfinite(y).all():
        raise ValueError("Nonfinite inference response")
    beta_ols, _, rank, singular = np.linalg.lstsq(x, y, rcond=None)
    if rank == 0:
        raise ValueError("Inference genes carry no signature information (rank zero)")
    if method == "ridge":
        gram = x.T @ x
        penalty = float(ridge_scale) * float(np.diag(gram).mean())
        beta = np.linalg.solve(gram + penalty * np.eye(x.shape[1]), x.T @ y)
    elif method == "ols":
        beta = beta_ols
    else:
        from scipy.optimize import nnls
        penalty = float(ridge_scale) * float(np.sum(x * x, axis=0).mean())
        beta, _ = nnls(np.vstack([x, np.sqrt(penalty) * np.eye(x.shape[1])]),
                       np.r_[y, np.zeros(x.shape[1])])
    unique = np.ones(len(f), dtype=bool)
    if rank < x.shape[1]:
        basis = np.linalg.svd(x, full_matrices=False)[2][:rank]
        gap = f - (f @ basis.T) @ basis
        unique = np.linalg.norm(gap, axis=1) <= 1e-10 * np.linalg.norm(f, axis=1)
    pred = f @ beta
    if method == "ols":
        pred[~unique] = np.nan
    return dict(task="B_query_conditioned", method=method,
                ridge_scale=float(ridge_scale) if method != "ols" else 0.0,
                experimental=method == "full_experimental", design_rank=int(rank),
                singular_values=singular, full_column_rank=rank == x.shape[1],
                coefficients=pd.Series(beta, index=q.columns),
                prediction=pd.Series(pred, index=evaluation_genes),
                identifiable_prediction=pd.Series(unique, index=evaluation_genes))

