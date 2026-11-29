"""Parse the three GEO series matrices into expression parquet and sample sheets."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402
from adbm.io import parse_series_matrix, sha256_file  # noqa: E402

SERIES_FILES = {
    "GSE63060": "GSE63060_series_matrix.txt.gz",
    "GSE63061": "GSE63061_series_matrix.txt.gz",
    "GSE140829": "GSE140829_series_matrix.txt.gz",
}


def _status_column(meta: pd.DataFrame) -> str | None:
    lookup = {str(column).lower(): column for column in meta.columns}
    for candidate in ("diagnosis", "status", "disease state", "disease_state", "group"):
        if candidate in lookup:
            return lookup[candidate]
    return None


def main() -> None:
    config = load_config()
    raw_dir = project_path(config["paths"]["data_raw"])
    processed_dir = ensure_dir(project_path(config["paths"]["data_processed"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))

    summary = []
    for accession, filename in SERIES_FILES.items():
        source = raw_dir / filename
        print(f"\nParsing {accession} from {source} ...")
        expression, meta, series_info = parse_series_matrix(source)
        expression = expression.astype("float32")

        expression_path = processed_dir / f"{accession}_expr.parquet"
        samples_path = processed_dir / f"{accession}_samples.csv"
        expression.to_parquet(expression_path)
        meta.to_csv(samples_path, encoding="utf-8")

        status_col = _status_column(meta)
        status_counts = (
            meta[status_col].value_counts(dropna=False).to_dict() if status_col else None
        )
        values = expression.to_numpy(dtype=float, copy=False)
        entry = {
            "accession": accession,
            "source_file": str(source),
            "source_sha256": sha256_file(source),
            "platform": series_info.get("!Series_platform_id"),
            "title": series_info.get("!Series_title"),
            "shape": list(expression.shape),
            "n_samples": int(meta.shape[0]),
            "n_probes": int(expression.shape[0]),
            "status_column": status_col,
            "status_counts": status_counts,
            "expression_min": float(np.nanmin(values)),
            "expression_median": float(np.nanmedian(values)),
            "expression_max": float(np.nanmax(values)),
            "metadata_columns": list(meta.columns),
        }
        summary.append(entry)
        print(json.dumps(entry, indent=2, ensure_ascii=False))

    summary_path = metadata_dir / "cohort_summary.json"
    summary_path.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"\nCohort summary written to {summary_path}")


if __name__ == "__main__":
    main()
