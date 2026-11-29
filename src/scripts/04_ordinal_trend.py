"""Ordinal trend test across CTL -> MCI -> AD in discovery and replication."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402
from adbm.dea import run_ordinal_trend  # noqa: E402

COHORTS = {"GSE63060": "status", "GSE63061": "status"}


def main() -> None:
    config = load_config()
    processed_dir = project_path(config["paths"]["data_processed"])
    tables_dir = ensure_dir(project_path(config["paths"]["results_tables"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))

    summary = []
    for accession, diagnosis_col in COHORTS.items():
        print(f"\n=== Ordinal trend {accession} ===")
        expression = pd.read_parquet(processed_dir / f"{accession}_gene_expr.parquet")
        metadata = pd.read_csv(processed_dir / f"{accession}_samples.csv", index_col=0)
        table, prepared = run_ordinal_trend(
            expression, metadata, diagnosis_col=diagnosis_col
        )
        table.to_csv(tables_dir / f"{accession}_ordinal_trend.csv", encoding="utf-8")
        row = {
            "accession": accession,
            "n_genes": int(table.shape[0]),
            "n_trend_fdr_0_05": int((table["adj_p_value"] < 0.05).sum()),
            "n_samples": int(table["n_samples"].iloc[0]),
            "top_genes": ", ".join(table.head(10).index.astype(str)),
            "design_notes": prepared.notes,
        }
        summary.append(row)
        print(json.dumps(row, indent=2, ensure_ascii=False))

    (metadata_dir / "ordinal_trend_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
