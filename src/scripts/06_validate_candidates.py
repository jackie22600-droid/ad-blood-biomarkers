"""Validate the frozen candidate list in the held-out GSE140829 cohort."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402
from adbm.dea import run_limma  # noqa: E402

ACCESSION = "GSE140829"


def _candidate_validation(
    candidates: pd.DataFrame,
    table: pd.DataFrame,
    *,
    effect_col: str = "log_fc",
    p_col: str = "p_value",
    direction_col: str,
    effect_threshold: float = 0.2,
) -> pd.DataFrame:
    out = pd.DataFrame(index=candidates.index)
    out.index.name = "gene_symbol"
    out["measured"] = out.index.isin(table.index)
    out["logfc"] = table.reindex(out.index)[effect_col]
    out["p_two_sided"] = table.reindex(out.index)[p_col]
    out["p_one_sided"] = out["p_two_sided"] / 2
    out["fdr"] = table.reindex(out.index)["adj_p_value"]
    out["same_direction"] = (
        np.sign(out["logfc"]) == np.sign(candidates[direction_col])
    ) & out["measured"]
    out["nominally_validated"] = out["same_direction"] & (out["p_one_sided"] < 0.05)
    out["validated_with_effect"] = out["nominally_validated"] & (
        out["logfc"].abs() >= effect_threshold
    )
    return out


def main() -> None:
    config = load_config()
    processed_dir = project_path(config["paths"]["data_processed"])
    tables_dir = ensure_dir(project_path(config["paths"]["results_tables"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))

    candidates = pd.read_csv(tables_dir / "replicated_candidates.csv", index_col=0)
    expression = pd.read_parquet(processed_dir / f"{ACCESSION}_gene_expr.parquet")
    metadata = pd.read_csv(processed_dir / f"{ACCESSION}_samples.csv", index_col=0)

    print("=== GSE140829 primary DEA (age + sex) ===")
    results, prepared, lambdas = run_limma(
        expression,
        metadata,
        diagnosis_col="diagnosis",
        batch_col=None,
        contrasts={"AD_vs_CTL": "AD", "MCI_vs_CTL": "MCI"},
        trend=True,
    )
    for contrast, table in results.items():
        table.to_csv(
            tables_dir / f"{ACCESSION}_{contrast}_dea.csv", encoding="utf-8"
        )
        print(
            contrast,
            "n_samples",
            table["n_samples"].iloc[0],
            "lambda",
            round(lambdas[contrast], 2),
        )

    ad_validation = _candidate_validation(
        candidates, results["AD_vs_CTL"], direction_col="discovery_logfc"
    )
    ad_validation.to_csv(tables_dir / "validation_AD_GSE140829.csv", encoding="utf-8")

    early = candidates.loc[candidates["early_candidate"]].copy()
    mci_validation = _candidate_validation(
        early, results["MCI_vs_CTL"], direction_col="discovery_logfc"
    )
    mci_validation.to_csv(
        tables_dir / "validation_MCI_GSE140829.csv", encoding="utf-8"
    )

    print("\n=== Batch-adjusted sensitivity ===")
    batch_results, batch_prepared, batch_lambdas = run_limma(
        expression,
        metadata,
        diagnosis_col="diagnosis",
        batch_col="batch",
        contrasts={"AD_vs_CTL": "AD", "MCI_vs_CTL": "MCI"},
        trend=True,
    )
    batch_ad_validation = _candidate_validation(
        candidates, batch_results["AD_vs_CTL"], direction_col="discovery_logfc"
    )
    batch_ad_validation.to_csv(
        tables_dir / "validation_AD_GSE140829_batch_adjusted.csv", encoding="utf-8"
    )

    nominal_genes = set(
        ad_validation.index[ad_validation["nominally_validated"]]
    )
    batch_genes = set(
        batch_ad_validation.index[batch_ad_validation["nominally_validated"]]
    )
    overlap = sorted(nominal_genes & batch_genes)
    pd.DataFrame(
        {
            "gene_symbol": sorted(nominal_genes | batch_genes),
            "nominal_validated": [
                gene in nominal_genes for gene in sorted(nominal_genes | batch_genes)
            ],
            "batch_adjusted_validated": [
                gene in batch_genes for gene in sorted(nominal_genes | batch_genes)
            ],
        }
    ).to_csv(tables_dir / "validation_overlap_GSE140829.csv", index=False)

    summary = {
        "accession": ACCESSION,
        "n_samples_primary": int(results["AD_vs_CTL"]["n_samples"].iloc[0]),
        "lambda_AD": lambdas["AD_vs_CTL"],
        "lambda_MCI": lambdas["MCI_vs_CTL"],
        "n_frozen_candidates": int(candidates.shape[0]),
        "n_measured": int(ad_validation["measured"].sum()),
        "n_same_direction": int(ad_validation["same_direction"].sum()),
        "n_nominally_validated": int(ad_validation["nominally_validated"].sum()),
        "n_validated_with_effect": int(ad_validation["validated_with_effect"].sum()),
        "n_early_candidates": int(early.shape[0]),
        "n_early_measured": int(mci_validation["measured"].sum()),
        "n_early_same_direction": int(mci_validation["same_direction"].sum()),
        "n_early_nominally_validated": int(mci_validation["nominally_validated"].sum()),
        "n_early_validated_with_effect": int(mci_validation["validated_with_effect"].sum()),
        "n_measured_batch_adjusted": int(batch_ad_validation["measured"].sum()),
        "n_validated_batch_adjusted": int(batch_ad_validation["nominally_validated"].sum()),
        "n_overlap_nominal_batch": len(overlap),
        "batch_design_notes": batch_prepared.notes,
        "validation_sha256_placeholder": None,
    }

    summary_path = metadata_dir / "validation_GSE140829_summary.json"
    summary_path.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))

    print("\nTop validated candidates:")
    print(
        ad_validation.sort_values("p_one_sided")
        .head(20)[["logfc", "p_one_sided", "fdr", "same_direction", "nominally_validated"]]
        .to_string()
    )


if __name__ == "__main__":
    main()
