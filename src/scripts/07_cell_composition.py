"""Marker-based ssGSEA leukocyte composition analysis."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402

COHORTS = {
    "GSE63060": {"diagnosis": "status", "sex": "gender", "age": "age"},
    "GSE63061": {"diagnosis": "status", "sex": "gender", "age": "age"},
    "GSE140829": {"diagnosis": "diagnosis", "sex": "Sex", "age": "age_at_draw"},
}


def _ssgsea_scores(expression: pd.DataFrame, gmt: Path) -> pd.DataFrame:
    import gseapy as gp

    result = gp.ssgsea(
        data=expression,
        gene_sets=str(gmt),
        outdir=None,
        min_size=3,
        max_size=500,
        sample_norm_method="rank",
        weight=0.25,
        no_plot=True,
        verbose=False,
    )
    long = result.res2d[["Name", "Term", "NES"]].copy()
    return long.pivot(index="Name", columns="Term", values="NES")


def _normalise_diagnosis(values: pd.Series) -> pd.Series:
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
    return values.astype(str).str.strip().str.lower().map(mapping)


def main() -> None:
    config = load_config()
    processed_dir = project_path(config["paths"]["data_processed"])
    tables_dir = ensure_dir(project_path(config["paths"]["results_tables"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))
    gmt = project_path("data/metadata/cell_markers.gmt")

    summary = []
    for accession, cols in COHORTS.items():
        print(f"\n=== Cell composition {accession} ===")
        expression = pd.read_parquet(processed_dir / f"{accession}_gene_expr.parquet")
        meta = pd.read_csv(processed_dir / f"{accession}_samples.csv", index_col=0)
        scores = _ssgsea_scores(expression, gmt)
        scores = scores.reindex(meta.index)
        scores.to_csv(processed_dir / f"{accession}_cell_scores.csv", encoding="utf-8")

        diagnosis = _normalise_diagnosis(meta[cols["diagnosis"]])
        age = pd.to_numeric(meta[cols["age"]], errors="coerce")
        sex_text = meta[cols["sex"]].astype(str).str.lower()
        sex_male = np.where(sex_text.str.startswith("m"), 1.0, np.where(sex_text.str.startswith("f"), 0.0, np.nan))

        frame = pd.DataFrame(
            {"diagnosis": diagnosis, "age": age, "sex_male": sex_male}, index=meta.index
        )
        frame = frame.loc[frame["diagnosis"].isin(["AD", "MCI", "CTL"])].dropna()
        scores = scores.loc[frame.index]
        design = pd.DataFrame({"Intercept": 1.0}, index=frame.index)
        design["AD"] = (frame["diagnosis"] == "AD").astype(float)
        design["MCI"] = (frame["diagnosis"] == "MCI").astype(float)
        design["age"] = frame["age"]
        design["sex_male"] = frame["sex_male"]

        rows = []
        for cell in scores.columns:
            y = scores[cell]
            fit = sm.OLS(y, design).fit()
            rows.append(
                {
                    "cell_type": cell,
                    "AD_beta": fit.params["AD"],
                    "AD_p": fit.pvalues["AD"],
                    "MCI_beta": fit.params["MCI"],
                    "MCI_p": fit.pvalues["MCI"],
                    "mean_AD": y.loc[frame["diagnosis"] == "AD"].mean(),
                    "mean_MCI": y.loc[frame["diagnosis"] == "MCI"].mean(),
                    "mean_CTL": y.loc[frame["diagnosis"] == "CTL"].mean(),
                }
            )
        table = pd.DataFrame(rows)
        table["AD_fdr"] = multipletests(table["AD_p"], method="fdr_bh")[1]
        table["MCI_fdr"] = multipletests(table["MCI_p"], method="fdr_bh")[1]
        table.to_csv(tables_dir / f"{accession}_cell_composition.csv", index=False)
        print(table.round(4).to_string(index=False))
        summary.append(
            {
                "accession": accession,
                "n_samples": int(frame.shape[0]),
                "n_cell_types": int(scores.shape[1]),
                "AD_significant": table.loc[table["AD_fdr"] < 0.05, "cell_type"].tolist(),
                "MCI_significant": table.loc[table["MCI_fdr"] < 0.05, "cell_type"].tolist(),
            }
        )

    (metadata_dir / "cell_composition_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
