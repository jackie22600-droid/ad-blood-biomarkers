"""Probe filtering, probe-to-gene collapse, and basic expression QC."""

from __future__ import annotations

import numpy as np
import pandas as pd


def filter_probes(
    expression: pd.DataFrame,
    *,
    min_mean: float = 5.0,
    min_variance: float = 0.1,
) -> pd.DataFrame:
    """Keep probes with sufficient mean expression and variance."""
    means = expression.mean(axis=1)
    variances = expression.var(axis=1)
    mask = (means > min_mean) & (variances > min_variance)
    return expression.loc[mask].copy()


def filter_probes_top_variance(
    expression: pd.DataFrame, *, fraction: float = 0.5
) -> pd.DataFrame:
    """Keep the most variable fraction of probes (data-adaptive filter)."""
    variances = expression.var(axis=1)
    cutoff = variances.quantile(1.0 - fraction)
    return expression.loc[variances >= cutoff].copy()


def filter_probes_variance_fraction(
    expression: pd.DataFrame,
    *,
    keep_fraction: float = 0.75,
    min_mean: float = 5.0,
) -> pd.DataFrame:
    """Keep probes above a mean floor and in the top ``keep_fraction`` by variance."""
    above_mean = expression.loc[expression.mean(axis=1) > min_mean]
    variances = above_mean.var(axis=1)
    cutoff = variances.quantile(1.0 - keep_fraction)
    return above_mean.loc[variances >= cutoff].copy()


def collapse_probes_to_genes(
    expression: pd.DataFrame,
    annotation: pd.DataFrame,
    *,
    method: str = "max_mean",
    drop_ambiguous: bool = False,
) -> pd.DataFrame:
    """Collapse multiple probes per gene to one representative probe.

    method:
      - max_mean: probe with the highest mean expression (primary)
      - max_variance: probe with the highest variance (sensitivity)
    drop_ambiguous: if True, drop probes whose platform field contained ``///``.
    """
    ann = annotation.dropna(subset=["gene_symbol"]).copy()
    if drop_ambiguous:
        ann = ann.loc[~ann["ambiguous_symbol"]]
    ann = ann.drop_duplicates("probe_id").set_index("probe_id")

    common = expression.index.intersection(ann.index)
    if len(common) == 0:
        raise ValueError("No probes intersect between expression and annotation")
    expr = expression.loc[common]
    ann = ann.loc[common]

    if method == "max_mean":
        score = expr.mean(axis=1)
    elif method == "max_variance":
        score = expr.var(axis=1)
    else:
        raise ValueError(f"Unknown collapse method: {method}")

    candidates = pd.DataFrame(
        {
            "probe_id": expr.index,
            "gene_symbol": ann["gene_symbol"].to_numpy(),
            "score": score.to_numpy(),
        }
    )
    chosen = (
        candidates.sort_values(["gene_symbol", "score"], ascending=[True, False])
        .drop_duplicates("gene_symbol")
        .set_index("gene_symbol")["probe_id"]
    )
    collapsed = expr.loc[chosen.to_numpy()].copy()
    collapsed.index = pd.Index(chosen.index, name="gene_symbol")
    return collapsed


def expression_value_summary(expression: pd.DataFrame) -> dict[str, float]:
    values = expression.to_numpy(dtype=float, copy=False)
    return {
        "min": float(np.nanmin(values)),
        "q25": float(np.nanquantile(values, 0.25)),
        "median": float(np.nanmedian(values)),
        "q75": float(np.nanquantile(values, 0.75)),
        "max": float(np.nanmax(values)),
        "mean": float(np.nanmean(values)),
        "sd": float(np.nanstd(values)),
    }


def looks_log_scale(expression: pd.DataFrame) -> bool:
    """Heuristic: Illumina log2 values are usually below 20 with median 5-10."""
    stats = expression_value_summary(expression)
    return stats["max"] < 20 and 4 <= stats["median"] <= 12


def sex_gene_check(expression: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    """Compare XIST/RPS4Y1 expression with metadata sex labels.

    Returns a per-sample table with XIST, RPS4Y1, metadata sex, and a flag.
    """
    genes = pd.Index(expression.index.astype(str))
    if "XIST" not in genes:
        raise ValueError("XIST not found in expression matrix")
    sex_col = next(
        (column for column in ("gender", "sex", "Sex") if column in metadata.columns),
        None,
    )
    if sex_col is None:
        raise ValueError("No sex/gender column in metadata")

    out = pd.DataFrame(index=metadata.index)
    out["XIST"] = expression.loc["XIST"]
    out["RPS4Y1"] = expression.loc["RPS4Y1"] if "RPS4Y1" in genes else np.nan
    out["metadata_sex"] = metadata[sex_col].astype(str).str.lower()
    out["xist_high"] = out["XIST"] > out["XIST"].median()
    out["rps4y1_high"] = out["RPS4Y1"] > out["RPS4Y1"].median()
    out["predicted_female"] = out["XIST"] > out["RPS4Y1"]
    out["sex_concordant"] = np.where(
        out["metadata_sex"].str.startswith("f"),
        out["predicted_female"],
        ~out["predicted_female"],
    )
    return out


def pca_scores(expression: pd.DataFrame, *, n_components: int = 5) -> pd.DataFrame:
    """PCA on samples using the most variable genes (z-scored across samples)."""
    top = expression.loc[expression.var(axis=1).sort_values(ascending=False).index[:2000]]
    matrix = top.to_numpy(dtype=float).T
    matrix = (matrix - matrix.mean(axis=0)) / matrix.std(axis=0, ddof=1)
    matrix = np.nan_to_num(matrix)
    centered = matrix - matrix.mean(axis=0)
    u, s, vt = np.linalg.svd(centered, full_matrices=False)
    scores = u[:, :n_components] * s[:n_components]
    variance = (s**2) / np.sum(s**2)
    out = pd.DataFrame(
        scores,
        index=expression.columns,
        columns=[f"PC{i + 1}" for i in range(scores.shape[1])],
    )
    out.attrs["variance_explained"] = variance[:n_components].tolist()
    return out
