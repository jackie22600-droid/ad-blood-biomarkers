"""Run limma differential expression in the discovery and replication cohorts.

GSE140829 is intentionally not analyzed here; it is held out until the candidate
list is frozen (see docs/analysis_decisions.md).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402
from adbm.dea import run_limma  # noqa: E402

COHORTS = {
    "GSE63060": {"diagnosis_column": "status", "batch_column": None},
    "GSE63061": {"diagnosis_column": "status", "batch_column": None},
}


def main() -> None:
    config = load_config()
    processed_dir = project_path(config["paths"]["data_processed"])
    tables_dir = ensure_dir(project_path(config["paths"]["results_tables"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))

    summary_rows = []
    for accession, spec in COHORTS.items():
        print(f"\n=== DEA {accession} ===")
        expression = pd.read_parquet(processed_dir / f"{accession}_gene_expr.parquet")
        metadata = pd.read_csv(
            processed_dir / f"{accession}_samples.csv", index_col=0
        )

        results, prepared, lambdas = run_limma(
            expression,
            metadata,
            diagnosis_col=spec["diagnosis_column"],
            batch_col=spec["batch_column"],
            contrasts={"AD_vs_CTL": "AD", "MCI_vs_CTL": "MCI"},
            trend=config["dea"]["ebayes_trend"],
        )

        for contrast, table in results.items():
            out_path = tables_dir / f"{accession}_{contrast}_dea.csv"
            table.to_csv(out_path, encoding="utf-8")
            n_fdr = int((table["adj_p_value"] < 0.05).sum())
            n_effect = int(
                (
                    (table["adj_p_value"] < 0.05)
                    & (table["log_fc"].abs() >= config["thresholds"]["discovery_abs_logfc"])
                ).sum()
            )
            n_up = int(
                (
                    (table["adj_p_value"] < 0.05)
                    & (table["log_fc"] >= config["thresholds"]["discovery_abs_logfc"])
                ).sum()
            )
            n_down = int(
                (
                    (table["adj_p_value"] < 0.05)
                    & (table["log_fc"] <= -config["thresholds"]["discovery_abs_logfc"])
                ).sum()
            )
            row = {
                "accession": accession,
                "contrast": contrast,
                "n_genes_tested": int(table.shape[0]),
                "n_samples": int(table["n_samples"].iloc[0]),
                "n_fdr_0_05": n_fdr,
                "n_fdr_and_abs_logfc_0_2": n_effect,
                "n_up": n_up,
                "n_down": n_down,
                "lambda": lambdas[contrast],
                "top_genes": ", ".join(table.head(10).index.astype(str)),
            }
            summary_rows.append(row)
            print(json.dumps(row, indent=2, ensure_ascii=False))

        design_info = {
            "accession": accession,
            "design_columns": list(prepared.design.columns),
            "n_samples_used": int(prepared.design.shape[0]),
            "dropped_samples": prepared.dropped_samples,
            "notes": prepared.notes,
        }
        (metadata_dir / f"{accession}_design.json").write_text(
            json.dumps(design_info, indent=2, ensure_ascii=False), encoding="utf-8"
        )

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(tables_dir / "dea_summary.csv", index=False)
    print("\nDEA summary written to results/tables/dea_summary.csv")


if __name__ == "__main__":
    main()
