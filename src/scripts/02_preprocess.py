"""QC, probe filtering, probe-to-gene collapse, sex checks, and PCA."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.annotate import mapping_summary, read_platform_annotation  # noqa: E402
from adbm.config import ensure_dir, load_config, project_path  # noqa: E402
from adbm.preprocess import (  # noqa: E402
    collapse_probes_to_genes,
    expression_value_summary,
    filter_probes_variance_fraction,
    looks_log_scale,
    pca_scores,
    sex_gene_check,
)

COHORTS = {
    "GSE63060": {"platform": "GPL6947", "annotation": "data/raw/GPL6947.annot.gz"},
    "GSE63061": {"platform": "GPL10558", "annotation": "data/raw/GPL10558.annot.gz"},
    "GSE140829": {"platform": "GPL15988", "annotation": "data/raw/GPL15988_platform_table.tsv"},
}


def _diagnosis_and_batch(meta: pd.DataFrame) -> tuple[str | None, str | None]:
    lookup = {str(column).lower(): column for column in meta.columns}
    diagnosis = next(
        (lookup[key] for key in ("diagnosis", "status") if key in lookup), None
    )
    batch = lookup.get("batch")
    return diagnosis, batch


def main() -> None:
    config = load_config()
    processed_dir = ensure_dir(project_path(config["paths"]["data_processed"]))
    tables_dir = ensure_dir(project_path(config["paths"]["results_tables"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))

    summary = []
    for accession, spec in COHORTS.items():
        print(f"\n=== {accession} ===")
        expression = pd.read_parquet(processed_dir / f"{accession}_expr.parquet")
        meta = pd.read_csv(processed_dir / f"{accession}_samples.csv", index_col=0)
        annotation = read_platform_annotation(spec["annotation"])

        if not looks_log_scale(expression):
            print("Values do not look log-scale; applying log2(x + 1)")
            expression = np.log2(expression.clip(lower=0) + 1)

        mapping = mapping_summary(expression.index, annotation)
        filtered = filter_probes_variance_fraction(
            expression,
            min_mean=config["preprocessing"]["min_mean_expr"],
            keep_fraction=config["preprocessing"]["variance_keep_fraction"],
        )
        genes = collapse_probes_to_genes(filtered, annotation, method="max_mean")
        genes = genes.astype("float32")

        genes_path = processed_dir / f"{accession}_gene_expr.parquet"
        genes.to_parquet(genes_path)

        retained_annotation = annotation.loc[
            annotation["probe_id"].isin(filtered.index)
        ].copy()
        retained_annotation.to_csv(
            processed_dir / f"{accession}_probe_annotation.csv", index=False
        )

        diagnosis_col, batch_col = _diagnosis_and_batch(meta)
        sex_result = None
        try:
            sex_check = sex_gene_check(genes, meta)
            sex_check.to_csv(processed_dir / f"{accession}_sex_check.csv")
            sex_result = {
                "n_concordant": int(sex_check["sex_concordant"].sum()),
                "n_samples": int(sex_check.shape[0]),
                "n_discordant": int((~sex_check["sex_concordant"]).sum()),
            }
        except Exception as exc:  # XIST may be absent after collapse
            sex_result = {"error": str(exc)}

        pca = pca_scores(genes, n_components=5)
        pca_out = pca.copy()
        if diagnosis_col is not None:
            pca_out["diagnosis"] = meta.loc[pca.index, diagnosis_col].values
        if batch_col is not None:
            pca_out["batch"] = meta.loc[pca.index, batch_col].values
        pca_out.to_csv(processed_dir / f"{accession}_pca.csv")

        hb_genes = [
            gene
            for gene in ("HBB", "HBA1", "HBA2", "HBD", "HBG1", "HBG2", "HBM", "HBQ1", "HBZ")
            if gene in genes.index
        ]
        hb_mean = float(genes.loc[hb_genes].mean().mean()) if hb_genes else None

        entry = {
            "accession": accession,
            "platform": spec["platform"],
            "mapping": mapping,
            "n_probes_before_filter": int(expression.shape[0]),
            "n_probes_after_filter": int(filtered.shape[0]),
            "n_genes": int(genes.shape[0]),
            "expression_summary_after_collapse": expression_value_summary(genes),
            "sex_check": sex_result,
            "pca_variance_explained": pca.attrs.get("variance_explained"),
            "hemoglobin_genes": hb_genes,
            "hemoglobin_mean": hb_mean,
            "housekeeping_present": {
                gene: gene in genes.index for gene in ("GAPDH", "ACTB", "B2M")
            },
        }
        summary.append(entry)
        print(json.dumps(entry, indent=2, ensure_ascii=False))

    summary_path = metadata_dir / "preprocess_summary.json"
    summary_path.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"\nPreprocessing summary written to {summary_path}")


if __name__ == "__main__":
    main()
