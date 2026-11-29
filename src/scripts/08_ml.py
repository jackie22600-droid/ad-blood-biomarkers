"""Nested-CV panel classifier, external validation, and APOE benchmarks."""

from __future__ import annotations

import json
import sys
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.calibration import calibration_curve
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score, roc_curve
from sklearn.model_selection import (
    GridSearchCV,
    RepeatedStratifiedKFold,
    StratifiedKFold,
    cross_val_predict,
)
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402

TRAIN_COHORTS = ["GSE63060", "GSE63061"]
VALIDATION = "GSE140829"
C_GRID = [0.01, 0.1, 1.0, 10.0]


def _load(accession: str, processed_dir: Path):
    expression = pd.read_parquet(processed_dir / f"{accession}_gene_expr.parquet")
    metadata = pd.read_csv(processed_dir / f"{accession}_samples.csv", index_col=0)
    return expression, metadata


def _diagnosis(metadata: pd.DataFrame, column: str) -> pd.Series:
    mapping = {
        "ad": "AD",
        "alzheimer": "AD",
        "alzheimer's disease": "AD",
        "mci": "MCI",
        "mild cognitive impairment": "MCI",
        "ctl": "CTL",
        "control": "CTL",
        "controls": "CTL",
        "normal": "CTL",
    }
    return metadata[column].astype(str).str.strip().str.lower().map(mapping)


def _zscore_within_cohort(expression: pd.DataFrame, genes: list[str]) -> pd.DataFrame:
    frame = expression.loc[genes].T
    return (frame - frame.mean()) / frame.std(ddof=1)


def _zscore_against_controls(
    expression: pd.DataFrame, genes: list[str], control_mask: pd.Series
) -> pd.DataFrame:
    frame = expression.loc[genes].T
    controls = frame.loc[control_mask]
    return ((frame - controls.mean()) / controls.std(ddof=1)).fillna(0)


def _zscore_all(expression: pd.DataFrame, genes: list[str]) -> pd.DataFrame:
    frame = expression.loc[genes].T
    return ((frame - frame.mean()) / frame.std(ddof=1)).fillna(0)


def _metrics(
    y_true: np.ndarray, probabilities: np.ndarray, *, is_probability: bool = True
) -> dict[str, float]:
    auc = roc_auc_score(y_true, probabilities)
    fpr, tpr, thresholds = roc_curve(y_true, probabilities)
    youden = tpr - fpr
    threshold = float(thresholds[int(np.argmax(youden))])
    predicted = (probabilities >= threshold).astype(int)
    tp = int(((predicted == 1) & (y_true == 1)).sum())
    tn = int(((predicted == 0) & (y_true == 0)).sum())
    fp = int(((predicted == 1) & (y_true == 0)).sum())
    fn = int(((predicted == 0) & (y_true == 1)).sum())
    sensitivity = tp / (tp + fn) if (tp + fn) else float("nan")
    specificity = tn / (tn + fp) if (tn + fp) else float("nan")
    observed_prevalence = float(np.mean(y_true))

    def ppv_npv(prevalence: float) -> tuple[float, float]:
        ppv = (sensitivity * prevalence) / (
            sensitivity * prevalence + (1 - specificity) * (1 - prevalence)
        )
        npv = (specificity * (1 - prevalence)) / (
            specificity * (1 - prevalence) + (1 - sensitivity) * prevalence
        )
        return ppv, npv

    ppv_obs, npv_obs = ppv_npv(observed_prevalence)
    ppv_20, npv_20 = ppv_npv(0.20)
    return {
        "auc": auc,
        "threshold_youden": threshold,
        "sensitivity": sensitivity,
        "specificity": specificity,
        "ppv_observed": ppv_obs,
        "npv_observed": npv_obs,
        "ppv_20pct": ppv_20,
        "npv_20pct": npv_20,
        "brier": (
            brier_score_loss(y_true, probabilities)
            if is_probability
            else float("nan")
        ),
        "n": int(len(y_true)),
        "observed_prevalence": observed_prevalence,
    }


def _bootstrap_auc(
    y_true: np.ndarray, probabilities: np.ndarray, *, n_boot: int = 2000, seed: int = 42
) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(n_boot):
        indices = rng.integers(0, len(y_true), len(y_true))
        if len(np.unique(y_true[indices])) < 2:
            continue
        values.append(roc_auc_score(y_true[indices], probabilities[indices]))
    return float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))


def _nested_cv_auc(
    X: pd.DataFrame, y: pd.Series, *, seed: int = 42
) -> tuple[float, np.ndarray]:
    outer = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=seed)
    oof = np.full(len(y), np.nan)
    for train_index, test_index in outer.split(X, y):
        inner = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        pipeline = Pipeline(
            [
                ("scale", StandardScaler()),
                (
                    "model",
                    LogisticRegression(
                        class_weight="balanced",
                        max_iter=5000,
                        random_state=seed,
                    ),
                ),
            ]
        )
        search = GridSearchCV(
            pipeline, {"model__C": C_GRID}, scoring="roc_auc", cv=inner, n_jobs=1
        )
        search.fit(X.iloc[train_index], y.iloc[train_index])
        oof[test_index] = search.predict_proba(X.iloc[test_index])[:, 1]
    mask = ~np.isnan(oof)
    return float(roc_auc_score(y[mask], oof[mask])), oof


def _nested_cv_with_selection(
    expressions: dict[str, pd.DataFrame],
    metadata_by_cohort: dict[str, pd.DataFrame],
    *,
    n_features: int = 20,
    n_repeats: int = 5,
    seed: int = 42,
) -> tuple[float, float, list[float], dict[str, int], list[str]]:
    """Honest repeated nested CV with feature selection inside outer folds.

    For each outer training fold:
      - z-score each cohort using training samples only;
      - select the top ``n_features`` genes by Welch t-statistic on training samples;
      - tune C by inner 5-fold CV and predict the held-out fold.
    This avoids the feature-selection and standardization leakage of the
    apparent fixed-panel CV.
    """
    common = expressions[TRAIN_COHORTS[0]].index
    for accession in TRAIN_COHORTS[1:]:
        common = common.intersection(expressions[accession].index)

    frames = []
    labels = []
    cohort_labels = []
    for accession in TRAIN_COHORTS:
        frame = expressions[accession].loc[common].T
        diagnosis = _diagnosis(metadata_by_cohort[accession], "status")
        keep = diagnosis.isin(["AD", "CTL"])
        frames.append(frame.loc[keep])
        labels.append((diagnosis.loc[keep] == "AD").astype(int))
        cohort_labels.append(pd.Series(accession, index=frame.loc[keep].index))
    X = pd.concat(frames)
    y = pd.concat(labels)
    cohort = pd.concat(cohort_labels)
    strata = cohort.astype(str) + "_" + y.astype(str)

    outer = RepeatedStratifiedKFold(
        n_splits=5, n_repeats=n_repeats, random_state=seed
    )
    per_repeat: dict[int, list[tuple[np.ndarray, np.ndarray]]] = {
        repeat: [] for repeat in range(n_repeats)
    }
    selection_counts: Counter[str] = Counter()

    for split_index, (train_index, test_index) in enumerate(outer.split(X, strata)):
        train_X = X.iloc[train_index]
        test_X = X.iloc[test_index]
        train_y = y.iloc[train_index]
        train_cohort = cohort.iloc[train_index]
        test_cohort = cohort.iloc[test_index]

        train_z = train_X.copy()
        test_z = test_X.copy()
        for accession in TRAIN_COHORTS:
            train_mask = train_cohort == accession
            if train_mask.sum() < 2:
                continue
            mean = train_X.loc[train_mask].mean()
            std = train_X.loc[train_mask].std(ddof=1).replace(0, np.nan)
            train_z.loc[train_mask] = (train_X.loc[train_mask] - mean) / std
            test_mask = test_cohort == accession
            if test_mask.sum() > 0:
                test_z.loc[test_mask] = (test_X.loc[test_mask] - mean) / std
        train_z = train_z.fillna(0)
        test_z = test_z.fillna(0)

        ad = train_y == 1
        ctl = train_y == 0
        mean_ad = train_z.loc[ad].mean()
        mean_ctl = train_z.loc[ctl].mean()
        var_ad = train_z.loc[ad].var(ddof=1)
        var_ctl = train_z.loc[ctl].var(ddof=1)
        standard_error = np.sqrt(
            var_ad / max(int(ad.sum()), 1) + var_ctl / max(int(ctl.sum()), 1)
        ).replace(0, np.nan)
        t_statistic = (mean_ad - mean_ctl) / standard_error
        selected = (
            t_statistic.abs().sort_values(ascending=False).head(n_features).index.tolist()
        )
        for gene in selected:
            selection_counts[gene] += 1

        inner = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        pipeline = Pipeline(
            [
                ("scale", StandardScaler()),
                (
                    "model",
                    LogisticRegression(
                        class_weight="balanced",
                        max_iter=5000,
                        random_state=seed,
                    ),
                ),
            ]
        )
        search = GridSearchCV(
            pipeline, {"model__C": C_GRID}, scoring="roc_auc", cv=inner, n_jobs=1
        )
        search.fit(train_z[selected], train_y)
        predictions = search.predict_proba(test_z[selected])[:, 1]
        per_repeat[split_index // 5].append((test_index, predictions))

    repeat_aucs = []
    for repeat, items in per_repeat.items():
        predictions = np.full(len(y), np.nan)
        for test_index, values in items:
            predictions[test_index] = values
        mask = ~np.isnan(predictions)
        repeat_aucs.append(float(roc_auc_score(y.iloc[mask], predictions[mask])))

    most_common = [gene for gene, _ in selection_counts.most_common(30)]
    return (
        float(np.mean(repeat_aucs)),
        float(np.std(repeat_aucs)),
        repeat_aucs,
        dict(selection_counts.most_common(50)),
        most_common,
    )


def _fit_final(X: pd.DataFrame, y: pd.Series, *, seed: int = 42):
    inner = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
    pipeline = Pipeline(
        [
            ("scale", StandardScaler()),
            (
                "model",
                LogisticRegression(
                    class_weight="balanced", max_iter=5000, random_state=seed
                ),
            ),
        ]
    )
    search = GridSearchCV(
        pipeline, {"model__C": C_GRID}, scoring="roc_auc", cv=inner, n_jobs=1
    )
    search.fit(X, y)
    return search.best_estimator_, search.best_params_


def _permutation_p(
    y_true: np.ndarray, probabilities: np.ndarray, *, n_perm: int = 1000, seed: int = 42
) -> float:
    observed = roc_auc_score(y_true, probabilities)
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(n_perm):
        shuffled = rng.permutation(y_true)
        if len(np.unique(shuffled)) < 2:
            continue
        if roc_auc_score(shuffled, probabilities) >= observed:
            count += 1
    return (count + 1) / (n_perm + 1)


def main() -> None:
    config = load_config()
    processed_dir = project_path(config["paths"]["data_processed"])
    tables_dir = ensure_dir(project_path(config["paths"]["results_tables"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))

    candidates = pd.read_csv(tables_dir / "replicated_candidates.csv", index_col=0)
    expressions = {accession: _load(accession, processed_dir) for accession in TRAIN_COHORTS + [VALIDATION]}

    available = [
        gene
        for gene in candidates.index
        if all(gene in expressions[accession][0].index for accession in TRAIN_COHORTS + [VALIDATION])
    ]
    top20 = [gene for gene in candidates.index if gene in available][:20]
    print(f"Frozen candidates: {len(candidates)}; available in all cohorts: {len(available)}; top20: {len(top20)}")

    train_frames = []
    train_labels = []
    for accession in TRAIN_COHORTS:
        expression, metadata = expressions[accession]
        diagnosis = _diagnosis(metadata, "status")
        frame = _zscore_within_cohort(expression, top20)
        frame = frame.loc[diagnosis.isin(["AD", "CTL"])]
        label = (diagnosis.loc[frame.index] == "AD").astype(int)
        train_frames.append(frame)
        train_labels.append(label)
    X_train = pd.concat(train_frames)
    y_train = pd.concat(train_labels)
    print("Training:", X_train.shape, y_train.value_counts().to_dict())

    apparent_auc, oof = _nested_cv_auc(X_train, y_train)
    model, best_params = _fit_final(X_train, y_train)
    honest_auc, honest_sd, honest_repeats, selection_counts, common_selected = (
        _nested_cv_with_selection(
            {accession: expressions[accession][0] for accession in TRAIN_COHORTS},
            {accession: expressions[accession][1] for accession in TRAIN_COHORTS},
            n_features=20,
        )
    )
    internal_auc = honest_auc
    print(
        "Apparent fixed-panel CV AUC (optimistic; panel selected on all training data):",
        round(apparent_auc, 3),
    )
    print(
        "Honest nested selection CV AUC:",
        round(honest_auc, 3),
        "sd",
        round(honest_sd, 3),
    )
    print("Most frequently selected genes:", ", ".join(common_selected[:10]))

    expression, metadata = expressions[VALIDATION]
    diagnosis = _diagnosis(metadata, "diagnosis")
    control_mask = diagnosis == "CTL"
    X_val = _zscore_against_controls(expression, top20, control_mask)
    X_val_all = _zscore_all(expression, top20)

    performance_rows = []
    predictions = pd.DataFrame(index=metadata.index)
    predictions["diagnosis"] = diagnosis
    predictions["prob_panel"] = model.predict_proba(X_val)[:, 1]
    predictions["prob_panel_allsample"] = model.predict_proba(X_val_all)[:, 1]

    for label, positive in [("AD", "AD"), ("MCI", "MCI")]:
        mask = diagnosis.isin([positive, "CTL"])
        y = (diagnosis.loc[mask] == positive).astype(int).to_numpy()
        probabilities = predictions.loc[mask, "prob_panel"].to_numpy()
        metrics = _metrics(y, probabilities)
        low, high = _bootstrap_auc(y, probabilities)
        metrics.update(
            {
                "model": "top20_panel",
                "cohort": VALIDATION,
                "contrast": f"{positive}_vs_CTL",
                "auc_ci_low": low,
                "auc_ci_high": high,
                "permutation_p": _permutation_p(y, probabilities),
                "internal_nested_cv_auc": honest_auc,
                "apparent_fixed_panel_cv_auc": apparent_auc,
                "honest_nested_selection_cv_auc": honest_auc,
                "standardization": "control_mean_sd",
                "best_C": best_params["model__C"],
            }
        )
        performance_rows.append(metrics)
        print(label, "external AUC", round(metrics["auc"], 3), "CI", round(low, 3), round(high, 3))

    # Signature score (weights from frozen meta-analysis)
    score_weights = candidates.loc[top20, "meta_beta_fe"]
    sig_scores = {}
    for accession in TRAIN_COHORTS + [VALIDATION]:
        expression, metadata = expressions[accession]
        genes = [gene for gene in top20 if gene in expression.index]
        if accession == VALIDATION:
            val_diagnosis = _diagnosis(metadata, "diagnosis")
            frame = _zscore_against_controls(
                expression, genes, val_diagnosis == "CTL"
            )
        else:
            frame = _zscore_within_cohort(expression, genes)
        sig_scores[accession] = (
            (frame * score_weights.loc[genes]).sum(axis=1)
            / score_weights.loc[genes].abs().sum()
        )
    predictions["signature_score"] = sig_scores[VALIDATION].reindex(metadata.index)
    for label, positive in [("AD", "AD"), ("MCI", "MCI")]:
        mask = diagnosis.isin([positive, "CTL"])
        y = (diagnosis.loc[mask] == positive).astype(int).to_numpy()
        probabilities = predictions.loc[mask, "signature_score"].to_numpy()
        metrics = _metrics(y, probabilities, is_probability=False)
        low, high = _bootstrap_auc(y, probabilities)
        metrics.update(
            {
                "model": "signature_score",
                "cohort": VALIDATION,
                "contrast": f"{positive}_vs_CTL",
                "auc_ci_low": low,
                "auc_ci_high": high,
                "permutation_p": _permutation_p(y, probabilities),
                "internal_nested_cv_auc": np.nan,
                "best_C": np.nan,
            }
        )
        performance_rows.append(metrics)

    # APOE and covariate benchmarks inside GSE140829
    apoe_text = metadata["apoe_status"].astype(str).str.upper()
    apoe_carrier = apoe_text.isin(["E3_E4", "E4_E4", "E2_E4"]).astype(float)
    apoe_carrier[metadata["apoe_status"].isna()] = np.nan
    age = (pd.to_numeric(metadata["age_at_draw"], errors="coerce") - 70) / 10
    sex_male = metadata["Sex"].astype(str).str.lower().str.startswith("m").astype(float)

    benchmark_defs = {
        "age_sex": pd.DataFrame({"age": age, "sex_male": sex_male}),
        "APOE": pd.DataFrame({"apoe": apoe_carrier}),
        "APOE_age_sex": pd.DataFrame({"apoe": apoe_carrier, "age": age, "sex_male": sex_male}),
        "panel20_APOE_age_sex": pd.concat(
            [X_val[top20], pd.DataFrame({"apoe": apoe_carrier, "age": age, "sex_male": sex_male})],
            axis=1,
        ),
    }
    benchmark_rows = []
    for name, X in benchmark_defs.items():
        for label, positive in [("AD", "AD"), ("MCI", "MCI")]:
            mask = diagnosis.isin([positive, "CTL"]) & X.notna().all(axis=1)
            y = (diagnosis.loc[mask] == positive).astype(int)
            pipeline = Pipeline(
                [
                    ("scale", StandardScaler()),
                    (
                        "model",
                        LogisticRegression(
                            class_weight="balanced", max_iter=5000, random_state=42
                        ),
                    ),
                ]
            )
            probabilities = cross_val_predict(
                pipeline,
                X.loc[mask],
                y,
                cv=StratifiedKFold(5, shuffle=True, random_state=42),
                method="predict_proba",
            )[:, 1]
            metrics = _metrics(y.to_numpy(), probabilities)
            metrics.update(
                {
                    "model": name,
                    "cohort": VALIDATION,
                    "contrast": f"{positive}_vs_CTL",
                    "auc_ci_low": np.nan,
                    "auc_ci_high": np.nan,
                    "permutation_p": np.nan,
                    "internal_nested_cv_auc": metrics["auc"],
                    "best_C": np.nan,
                }
            )
            benchmark_rows.append(metrics)

    standardization_rows = []
    for label, positive in [("AD", "AD"), ("MCI", "MCI")]:
        mask = diagnosis.isin([positive, "CTL"])
        y = (diagnosis.loc[mask] == positive).astype(int).to_numpy()
        for method, column in [
            ("control_mean_sd", "prob_panel"),
            ("all_sample_mean_sd", "prob_panel_allsample"),
        ]:
            probabilities = predictions.loc[mask, column].to_numpy()
            standardization_rows.append(
                {
                    "model": "top20_panel",
                    "contrast": f"{positive}_vs_CTL",
                    "standardization": method,
                    "auc": roc_auc_score(y, probabilities),
                    "n": int(len(y)),
                }
            )
    pd.DataFrame(standardization_rows).to_csv(
        tables_dir / "ml_standardization_sensitivity.csv", index=False
    )

    pd.DataFrame(
        [
            {
                "method": "honest_nested_selection",
                "auc_mean": honest_auc,
                "auc_sd": honest_sd,
                "repeat_aucs": json.dumps(honest_repeats),
                "n_features": 20,
                "apparent_fixed_panel_cv_auc": apparent_auc,
                "selection_counts": json.dumps(selection_counts),
            }
        ]
    ).to_csv(tables_dir / "ml_internal_cv.csv", index=False)

    performance = pd.DataFrame(performance_rows)
    performance.to_csv(tables_dir / "ml_performance.csv", index=False)
    benchmark = pd.DataFrame(benchmark_rows)
    benchmark.to_csv(tables_dir / "ml_benchmarks_GSE140829.csv", index=False)
    predictions.to_csv(tables_dir / "ml_predictions_GSE140829.csv")

    summary = {
        "training_cohorts": TRAIN_COHORTS,
        "validation_cohort": VALIDATION,
        "n_frozen_candidates": int(candidates.shape[0]),
        "n_available_all_cohorts": len(available),
        "panel_genes": top20,
        "apparent_fixed_panel_cv_auc": apparent_auc,
        "honest_nested_selection_cv_auc": honest_auc,
        "honest_nested_selection_cv_sd": honest_sd,
        "honest_repeat_aucs": honest_repeats,
        "selection_counts": selection_counts,
        "standardization_sensitivity": standardization_rows,
        "best_params": best_params,
        "performance": performance.to_dict(orient="records"),
        "benchmarks": benchmark.to_dict(orient="records"),
    }
    (metadata_dir / "ml_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, default=float), encoding="utf-8"
    )
    print("\nPerformance:")
    print(performance[["model", "contrast", "auc", "auc_ci_low", "auc_ci_high", "sensitivity", "specificity"]].round(3).to_string(index=False))
    print("\nBenchmarks:")
    print(benchmark[["model", "contrast", "auc"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
