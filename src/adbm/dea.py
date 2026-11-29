"""limma-style differential expression via pylimma, with design helpers."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np
import pandas as pd
from pylimma import contrasts_fit, e_bayes, lm_fit, make_contrasts, top_table
from pylimma.batch import wsva
from scipy.stats import chi2


DIAGNOSIS_ALIASES = {
    "ad": "AD",
    "alzheimer": "AD",
    "alzheimer's disease": "AD",
    "alzheimers disease": "AD",
    "mci": "MCI",
    "mild cognitive impairment": "MCI",
    "ctl": "CTL",
    "control": "CTL",
    "controls": "CTL",
    "normal": "CTL",
    "cognitively normal": "CTL",
}


@dataclass
class DesignResult:
    design: pd.DataFrame
    metadata: pd.DataFrame
    diagnosis_col: str
    sex_col: str | None
    dropped_samples: list[str]
    notes: list[str]


def _normalise_diagnosis(value: object) -> str | None:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None
    text = str(value).strip().lower()
    return DIAGNOSIS_ALIASES.get(text)


def _find_column(columns: Iterable[str], candidates: Iterable[str]) -> str | None:
    lookup = {str(column).strip().lower(): column for column in columns}
    for candidate in candidates:
        if candidate.lower() in lookup:
            return lookup[candidate.lower()]
    return None


def prepare_metadata(
    metadata: pd.DataFrame,
    *,
    diagnosis_col: str | None = None,
    groups: tuple[str, ...] = ("AD", "MCI", "CTL"),
    batch_col: str | None = None,
    min_batch_size: int = 10,
) -> DesignResult:
    """Normalise diagnosis/age/sex, drop samples with missing covariates."""
    diagnosis_col = diagnosis_col or _find_column(
        metadata.columns, ("diagnosis", "status", "disease state", "disease_state", "group")
    )
    if diagnosis_col is None:
        raise ValueError("No diagnosis/status column found")
    sex_col = _find_column(metadata.columns, ("gender", "sex"))
    age_col = _find_column(metadata.columns, ("age", "age_at_draw", "age at draw"))

    meta = metadata.copy()
    meta["diagnosis"] = meta[diagnosis_col].map(_normalise_diagnosis)
    meta = meta.loc[meta["diagnosis"].isin(groups)].copy()

    if age_col is not None:
        meta["age"] = pd.to_numeric(meta[age_col], errors="coerce")
    else:
        meta["age"] = np.nan

    if sex_col is not None:
        sex_text = meta[sex_col].astype(str).str.strip().str.lower()
        meta["sex_male"] = np.where(
            sex_text.str.startswith("m"), 1.0, np.where(sex_text.str.startswith("f"), 0.0, np.nan)
        )
    else:
        meta["sex_male"] = np.nan

    required = ["diagnosis", "age", "sex_male"]
    dropped = meta.index[meta[required].isna().any(axis=1)].tolist()
    meta = meta.dropna(subset=required).copy()

    notes: list[str] = []
    if dropped:
        notes.append(f"Dropped {len(dropped)} samples with missing age/sex/diagnosis")

    if batch_col is not None and batch_col in meta.columns:
        batch = meta[batch_col].astype(str)
        counts = batch.value_counts()
        small = counts[counts < min_batch_size].index
        meta["batch_group"] = batch.where(~batch.isin(small), "other")
        notes.append(
            f"Batch column '{batch_col}': {batch.nunique()} levels; "
            f"{len(small)} merged into 'other'"
        )
    else:
        meta["batch_group"] = "all"

    design = pd.DataFrame({"Intercept": 1.0}, index=meta.index)
    design["AD"] = (meta["diagnosis"] == "AD").astype(float)
    design["MCI"] = (meta["diagnosis"] == "MCI").astype(float)
    design["age"] = meta["age"].astype(float)
    design["sex_male"] = meta["sex_male"].astype(float)

    if batch_col is not None and batch_col in meta.columns:
        dummies = pd.get_dummies(
            meta["batch_group"], prefix="batch", drop_first=True, dtype=float
        )
        design = design.join(dummies)

    # Drop all-zero or constant columns (except intercept)
    keep = []
    for column in design.columns:
        if column == "Intercept" or design[column].nunique(dropna=False) > 1:
            keep.append(column)
    design = design[keep]

    rank = int(np.linalg.matrix_rank(design.to_numpy(dtype=float)))
    if rank < design.shape[1]:
        notes.append(
            f"Design matrix rank {rank} < {design.shape[1]} columns; review aliasing"
        )

    return DesignResult(
        design=design,
        metadata=meta,
        diagnosis_col=diagnosis_col,
        sex_col=sex_col,
        dropped_samples=dropped,
        notes=notes,
    )


def genomic_inflation_lambda(p_values: pd.Series) -> float:
    p = p_values.dropna().clip(lower=1e-300, upper=1.0).to_numpy()
    if len(p) == 0:
        return float("nan")
    observed = chi2.isf(p, df=1)
    return float(np.median(observed) / chi2.ppf(0.5, df=1))


def run_ordinal_trend(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
    *,
    diagnosis_col: str | None = None,
    trend: bool = True,
) -> tuple[pd.DataFrame, DesignResult]:
    """Test a linear CTL(0) -> MCI(1) -> AD(2) trend with age/sex adjustment."""
    prepared = prepare_metadata(metadata, diagnosis_col=diagnosis_col)
    samples = expression.columns.intersection(prepared.metadata.index)
    expression = expression.loc[:, samples]
    meta = prepared.metadata.loc[samples]
    stage = meta["diagnosis"].map({"CTL": 0, "MCI": 1, "AD": 2}).astype(float)
    design = prepared.design.loc[samples, ["Intercept", "age", "sex_male"]].copy()
    design["stage"] = stage

    fit = e_bayes(lm_fit(expression, design), trend=trend)
    coefficient_index = list(fit["coef_names"]).index("stage")
    table = top_table(
        fit, coef="stage", number=expression.shape[0], adjust_method="BH"
    )
    raw = pd.DataFrame(
        {
            "se_raw": fit["stdev_unscaled"][:, coefficient_index] * fit["sigma"],
            "df_residual": fit["df_residual"],
        },
        index=pd.Index(fit["genes"], name="gene_symbol"),
    )
    table = table.join(raw, how="left")
    table["n_samples"] = len(samples)
    table["trend"] = "CTL_to_MCI_to_AD"
    table = table.sort_values("p_value")
    return table, prepared


def run_limma(
    expression: pd.DataFrame,
    metadata: pd.DataFrame,
    *,
    diagnosis_col: str | None = None,
    batch_col: str | None = None,
    contrasts: dict[str, str] | None = None,
    min_batch_size: int = 10,
    trend: bool = True,
    robust: bool = False,
    n_surrogates: int = 0,
) -> tuple[dict[str, pd.DataFrame], DesignResult, dict[str, float]]:
    """Fit limma models and return one result table per contrast.

    Expression is genes x samples. The primary SE used downstream is the
    unmoderated SE (stdev_unscaled * sigma), which matches OLS; the moderated
    SE (log_fc / moderated t) is retained as a sensitivity column.
    """
    prepared = prepare_metadata(
        metadata,
        diagnosis_col=diagnosis_col,
        batch_col=batch_col,
        min_batch_size=min_batch_size,
    )
    samples = expression.columns.intersection(prepared.metadata.index)
    if len(samples) < 5:
        raise ValueError("Fewer than 5 samples shared between expression and metadata")
    expression = expression.loc[:, samples]
    design = prepared.design.loc[samples]
    meta = prepared.metadata.loc[samples]

    if n_surrogates > 0:
        sv = wsva(
            expression.to_numpy(dtype=float),
            design.to_numpy(dtype=float),
            n_sv=n_surrogates,
        )
        if sv.ndim == 1:
            sv = sv.reshape(-1, 1)
        sv_frame = pd.DataFrame(
            sv,
            index=expression.columns,
            columns=[f"SV{i + 1}" for i in range(sv.shape[1])],
        )
        design = pd.concat([design, sv_frame], axis=1)
        prepared.notes.append(f"Added {n_surrogates} surrogate variables (wsva)")

    fit = lm_fit(expression, design)
    if contrasts is None:
        contrasts = {"AD_vs_CTL": "AD", "MCI_vs_CTL": "MCI"}
    contrast_matrix = make_contrasts(levels=design, **contrasts)
    fit = contrasts_fit(fit, contrasts=contrast_matrix)
    fit = e_bayes(fit, trend=trend, robust=robust)

    genes = pd.Index(fit["genes"], name="gene_symbol")
    contrast_names = list(fit["contrast_names"])

    results: dict[str, pd.DataFrame] = {}
    lambdas: dict[str, float] = {}
    for contrast_index, name in enumerate(contrast_names):
        # Each contrast has its own unscaled standard error column.
        raw = pd.DataFrame(
            {
                "se_raw": fit["stdev_unscaled"][:, contrast_index] * fit["sigma"],
                "df_residual": fit["df_residual"],
                "moderated_t": fit["t"][:, contrast_index],
                "moderated_p": fit["p_value"][:, contrast_index],
            },
            index=genes,
        )
        table = top_table(
            fit, coef=name, number=expression.shape[0], adjust_method="BH"
        )
        table = table.join(raw, how="left")
        table["se_moderated"] = (table["log_fc"] / table["t"]).abs()
        table["n_samples"] = len(samples)
        table["contrast"] = name
        table = table.sort_values("p_value")
        results[name] = table
        lambdas[name] = genomic_inflation_lambda(table["p_value"])

    return results, prepared, lambdas
