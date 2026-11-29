"""Download GEO series matrices and platform annotations, then parse sample sheets."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402
from adbm.io import (  # noqa: E402
    download_file,
    extract_gpl15988_platform_table,
    parse_series_matrix,
    write_manifest,
)

SERIES = {
    "GSE63060": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63060/matrix/GSE63060_series_matrix.txt.gz",
        "file": "GSE63060_series_matrix.txt.gz",
    },
    "GSE63061": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63061/matrix/GSE63061_series_matrix.txt.gz",
        "file": "GSE63061_series_matrix.txt.gz",
    },
    "GSE140829": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/GSE140829/matrix/GSE140829_series_matrix.txt.gz",
        "file": "GSE140829_series_matrix.txt.gz",
    },
}

PLATFORMS = {
    "GPL6947": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6947/annot/GPL6947.annot.gz",
        "file": "GPL6947.annot.gz",
    },
    "GPL10558": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz",
        "file": "GPL10558.annot.gz",
    },
    "GPL15988": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL15nnn/GPL15988/soft/GPL15988_family.soft.gz",
        "file": "GPL15988_platform_table.tsv",
        "extract_platform_table": True,
    },
}


def _find_status_column(meta: pd.DataFrame) -> str | None:
    candidates = ["diagnosis", "status", "disease state", "disease_state", "group"]
    lower = {str(col).lower(): col for col in meta.columns}
    for candidate in candidates:
        if candidate in lower:
            return lower[candidate]
    return None


def main() -> None:
    config = load_config()
    raw_dir = ensure_dir(project_path(config["paths"]["data_raw"]))
    processed_dir = ensure_dir(project_path(config["paths"]["data_processed"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))

    manifest_entries = []

    for accession, spec in SERIES.items():
        destination = raw_dir / spec["file"]
        print(f"\nDownloading {accession} -> {destination}")
        manifest_entries.append(download_file(spec["url"], destination))

    for platform, spec in PLATFORMS.items():
        destination = raw_dir / spec["file"]
        print(f"\nDownloading {platform} -> {destination}")
        if spec.get("extract_platform_table"):
            manifest_entries.append(
                extract_gpl15988_platform_table(spec["url"], destination)
            )
        else:
            manifest_entries.append(download_file(spec["url"], destination))

    manifest_path = write_manifest(
        manifest_entries, metadata_dir / "download_manifest.json"
    )
    print(f"\nManifest written to {manifest_path}")

    summary = []
    for accession, spec in SERIES.items():
        source = raw_dir / spec["file"]
        print(f"\nParsing {accession} ...")
        expression, meta, series_info = parse_series_matrix(source)

        expression = expression.astype("float32")
        expression_path = processed_dir / f"{accession}_expr.parquet"
        samples_path = processed_dir / f"{accession}_samples.csv"
        expression.to_parquet(expression_path)
        meta.to_csv(samples_path, encoding="utf-8")

        status_col = _find_status_column(meta)
        status_counts = (
            meta[status_col].value_counts(dropna=False).to_dict() if status_col else None
        )
        values = expression.to_numpy().ravel()
        entry = {
            "accession": accession,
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
