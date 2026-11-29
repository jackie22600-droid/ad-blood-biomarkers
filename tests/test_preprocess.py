import numpy as np
import pandas as pd

from adbm.preprocess import collapse_probes_to_genes, filter_probes, looks_log_scale


def _example():
    expression = pd.DataFrame(
        {
            "S1": [10.0, 8.0, 7.0],
            "S2": [10.2, 8.2, 7.1],
            "S3": [10.1, 8.1, 7.2],
        },
        index=["P1", "P2", "P3"],
    )
    annotation = pd.DataFrame(
        {
            "probe_id": ["P1", "P2", "P3"],
            "gene_symbol": ["A", "A", "B"],
            "gene_symbol_key": ["A", "A", "B"],
            "entrez_id": ["1", "1", "2"],
            "ambiguous_symbol": [False, False, False],
        }
    )
    return expression, annotation


def test_collapse_picks_highest_mean_probe():
    expression, annotation = _example()
    collapsed = collapse_probes_to_genes(expression, annotation, method="max_mean")
    assert list(collapsed.index) == ["A", "B"]
    assert collapsed.loc["A", "S1"] == 10.0  # P1, not P2
    assert collapsed.loc["B", "S1"] == 7.0


def test_collapse_picks_highest_variance_probe():
    expression, annotation = _example()
    expression.loc["P2"] = [8.0, 9.0, 7.0]  # higher variance than P1
    collapsed = collapse_probes_to_genes(expression, annotation, method="max_variance")
    assert collapsed.loc["A", "S1"] == 8.0


def test_filter_probes_applies_mean_and_variance():
    expression, _ = _example()
    expression.loc["P4"] = [1.0, 1.0, 1.0]  # low mean, zero variance
    filtered = filter_probes(expression, min_mean=5.0, min_variance=0.001)
    assert "P4" not in filtered.index
    assert "P1" in filtered.index


def test_looks_log_scale():
    expression, _ = _example()
    assert looks_log_scale(expression) is True
    raw = expression * 100
    assert looks_log_scale(raw) is False
