"""Regression checks for the two distinct response tasks."""
import numpy as np
import pandas as pd
import pytest

from picn import fit_response, transfer_response


def test_transfer_and_signed_query_fit():
    q = pd.DataFrame([[1, 0], [0, 1], [1, 2]], index=list("abc"), columns=["A", "B"])
    held = ["c"]
    fixed = transfer_response(q, pd.Series({"B": 1, "A": 1}), held)
    query = pd.Series({"b": -2, "a": 3})
    fitted = fit_response(q, query, held)
    assert fixed["task"] != fitted["task"]
    assert fixed["prediction"]["c"] == 3
    assert fitted["method"] == "ridge" and not fitted["experimental"]
    np.testing.assert_allclose(fitted["coefficients"], [3 / 1.05, -2 / 1.05])
    assert np.isclose(fitted["prediction"]["c"], -1 / 1.05)
    ols_fit = fit_response(q, query, held, method="ols")
    assert ols_fit["method"] == "ols" and not ols_fit["experimental"]
    assert np.isclose(ols_fit["prediction"]["c"], -1)
    constrained = fit_response(q, query, held, method="full_experimental")
    assert constrained["experimental"]
    np.testing.assert_allclose(constrained["coefficients"], [3 / 1.05, 0])
    with pytest.raises(ValueError, match="overlap"):
        fit_response(q, query, ["a"])


def test_rank_deficient_query_fit_flags_only_unsupported_predictions():
    q = pd.DataFrame([[1, 1], [2, 2], [1, 0]], index=list("abc"))
    result = fit_response(q, pd.Series({"a": 2}), ["b", "c"], method="ols")
    assert result["design_rank"] == 1
    assert np.isclose(result["prediction"]["b"], 4)
    assert not result["identifiable_prediction"]["c"]
    assert np.isnan(result["prediction"]["c"])

