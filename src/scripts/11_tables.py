"""Build manuscript tables as Markdown and CSV."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402

CONFIG = load_config()
PROCESSED = project_path(CONFIG["paths"]["data_processed"])
TABLES = ensure_dir(project_path(CONFIG["paths"]["results_tables"]))
METADATA = project_path(CONFIG["paths"]["data_metadata"])


def _diagnosis(values: pd.Series) -> pd.Series:
    mapping = {
        "ad": "AD",
        "mci": "MCI",
        "ctl": "CTL",
        "control": "CTL",
        "controls": "CTL",
        "normal": "CTL",
    }
    return values.astype(str).str.strip().str.lower().map(mapping)


def table1() -> pd.DataFrame:
    rows = []
    specs = {
        "GSE63060": ("status", "age", "gender", "GPL6947"),
        "GSE63061": ("status", "age", "gender", "GPL10558"),
        "GSE140829": ("diagnosis", "age_at_draw", "Sex", "GPL15988"),
    }
    for accession, (diagnosis_col, age_col, sex_col, platform) in specs.items():
        meta = pd.read_csv(PROCESSED / f"{accession}_samples.csv", index_col=0)
        diagnosis = _diagnosis(meta[diagnosis_col])
        age = pd.to_numeric(meta[age_col], errors="coerce")
        female = meta[sex_col].astype(str).str.lower().str.startswith("f").mean() * 100
        row = {
            "Cohort": accession,
            "Platform": platform,
            "N": int(len(meta)),
            "AD": int((diagnosis == "AD").sum()),
            "MCI": int((diagnosis == "MCI").sum()),
            "CTL": int((diagnosis == "CTL").sum()),
            "Age, mean (SD)": f"{age.mean():.1f} ({age.std():.1f})",
            "Female, %": f"{female:.1f}",
            "APOE available": "Yes" if "apoe_status" in meta.columns else "No",
        }
        rows.append(row)
    frame = pd.DataFrame(rows)
    frame.to_csv(TABLES / "table1_cohorts.csv", index=False)
    (TABLES / "table1_cohorts.md").write_text(
        frame.to_markdown(index=False), encoding="utf-8"
    )
    return frame


def table2() -> pd.DataFrame:
    summary = pd.read_csv(TABLES / "dea_summary.csv")
    validation = json.loads(
        (METADATA / "validation_GSE140829_summary.json").read_text(encoding="utf-8")
    )
    rows = []
    for _, row in summary.iterrows():
        rows.append(
            {
                "Cohort": row["accession"],
                "Contrast": row["contrast"],
                "N": row["n_samples"],
                "Genes tested": row["n_genes_tested"],
                "FDR < 0.05": row["n_fdr_0_05"],
                "FDR < 0.05 and abs(logFC) >= 0.2": row["n_fdr_and_abs_logfc_0_2"],
                "Up": row["n_up"],
                "Down": row["n_down"],
                "Genomic inflation lambda": f"{row['lambda']:.2f}",
            }
        )
    rows.append(
        {
            "Cohort": "GSE140829",
            "Contrast": "AD_vs_CTL",
            "N": validation["n_samples_primary"],
            "Genes tested": "",
            "FDR < 0.05": "",
            "FDR < 0.05 and abs(logFC) >= 0.2": "",
            "Up": "",
            "Down": "",
            "Genomic inflation lambda": f"{validation['lambda_AD']:.2f}",
        }
    )
    frame = pd.DataFrame(rows)
    frame.to_csv(TABLES / "table2_dea.csv", index=False)
    (TABLES / "table2_dea.md").write_text(
        frame.to_markdown(index=False), encoding="utf-8"
    )
    return frame


def table3() -> pd.DataFrame:
    candidates = pd.read_csv(TABLES / "replicated_candidates.csv", index_col=0)
    validation = pd.read_csv(TABLES / "validation_AD_GSE140829.csv", index_col=0)
    top = candidates.head(20).copy()
    top["Validation logFC"] = validation.reindex(top.index)["logfc"]
    top["Validation one-sided P"] = validation.reindex(top.index)["p_one_sided"]
    top["Validated"] = validation.reindex(top.index)["nominally_validated"]
    frame = top.reset_index()[
        [
            "gene_symbol",
            "discovery_logfc",
            "discovery_fdr",
            "replication_logfc",
            "replication_p_one_sided",
            "meta_beta_fe",
            "meta_fdr_fe",
            "mci_meta_fdr",
            "Validation logFC",
            "Validation one-sided P",
            "Validated",
            "early_candidate",
        ]
    ].rename(
        columns={
            "gene_symbol": "Gene",
            "discovery_logfc": "Discovery logFC",
            "discovery_fdr": "Discovery FDR",
            "replication_logfc": "Replication logFC",
            "replication_p_one_sided": "Replication one-sided P",
            "meta_beta_fe": "Meta logFC",
            "meta_fdr_fe": "Meta FDR",
            "mci_meta_fdr": "MCI meta FDR",
            "early_candidate": "Early candidate",
        }
    )
    for column in [
        "Discovery logFC",
        "Replication logFC",
        "Meta logFC",
        "Validation logFC",
    ]:
        frame[column] = frame[column].map(lambda value: f"{value:.3f}" if pd.notna(value) else "")
    for column in [
        "Discovery FDR",
        "Replication one-sided P",
        "Meta FDR",
        "MCI meta FDR",
        "Validation one-sided P",
    ]:
        frame[column] = frame[column].map(
            lambda value: f"{value:.2e}" if pd.notna(value) else ""
        )
    frame.to_csv(TABLES / "table3_candidates.csv", index=False)
    (TABLES / "table3_candidates.md").write_text(
        frame.to_markdown(index=False), encoding="utf-8"
    )
    return frame


def table4() -> pd.DataFrame:
    rows = []
    for contrast in ["AD", "MCI"]:
        for direction in ["up", "down"]:
            path = TABLES / f"enrichment_{contrast}_{direction}.csv"
            if not path.exists():
                continue
            frame = pd.read_csv(path).sort_values("Adjusted P-value").head(8)
            for _, row in frame.iterrows():
                rows.append(
                    {
                        "Contrast": contrast,
                        "Direction": direction,
                        "Database": row["Gene_set"],
                        "Term": row["Term"],
                        "Adjusted P": row["Adjusted P-value"],
                        "Overlap": row["Overlap"],
                    }
                )
    frame = pd.DataFrame(rows)
    frame["Adjusted P"] = frame["Adjusted P"].map(lambda value: f"{value:.2e}")
    frame.to_csv(TABLES / "table4_enrichment.csv", index=False)
    (TABLES / "table4_enrichment.md").write_text(
        frame.to_markdown(index=False), encoding="utf-8"
    )
    return frame


def table5() -> pd.DataFrame:
    performance = pd.read_csv(TABLES / "ml_performance.csv")
    benchmarks = pd.read_csv(TABLES / "ml_benchmarks_GSE140829.csv")
    internal = pd.read_csv(TABLES / "ml_internal_cv.csv")
    rows = [
        {
            "Model": "20-gene classifier (internal, honest nested selection)",
            "Contrast": "AD_vs_CTL",
            "AUC": f"{internal.loc[0, 'auc_mean']:.3f} ± {internal.loc[0, 'auc_sd']:.3f}",
            "95% CI": "5 repeats",
            "Sensitivity": "",
            "Specificity": "",
            "Brier": "",
        },
        {
            "Model": "20-gene classifier (internal, apparent fixed panel)",
            "Contrast": "AD_vs_CTL",
            "AUC": f"{internal.loc[0, 'apparent_fixed_panel_cv_auc']:.3f}",
            "95% CI": "optimistic comparator",
            "Sensitivity": "",
            "Specificity": "",
            "Brier": "",
        },
    ]
    model_labels = {
        "top20_panel": "frozen top-20 panel (external)",
        "signature_score": "signature score (external)",
    }
    for _, row in performance.iterrows():
        rows.append(
            {
                "Model": model_labels.get(row["model"], row["model"]),
                "Contrast": row["contrast"],
                "AUC": f"{row['auc']:.3f}",
                "95% CI": f"{row['auc_ci_low']:.3f}-{row['auc_ci_high']:.3f}",
                "Sensitivity": f"{row['sensitivity']:.3f}",
                "Specificity": f"{row['specificity']:.3f}",
                "Brier": f"{row['brier']:.3f}" if pd.notna(row["brier"]) else "",
            }
        )
    for _, row in benchmarks.iterrows():
        rows.append(
            {
                "Model": row["model"] + " (internal CV)",
                "Contrast": row["contrast"],
                "AUC": f"{row['auc']:.3f}",
                "95% CI": "",
                "Sensitivity": f"{row['sensitivity']:.3f}",
                "Specificity": f"{row['specificity']:.3f}",
                "Brier": f"{row['brier']:.3f}" if pd.notna(row["brier"]) else "",
            }
        )
    frame = pd.DataFrame(rows)
    frame.to_csv(TABLES / "table5_ml.csv", index=False)
    (TABLES / "table5_ml.md").write_text(
        frame.to_markdown(index=False), encoding="utf-8"
    )
    return frame


def main() -> None:
    for function in [table1, table2, table3, table4, table5]:
        frame = function()
        print(f"{function.__name__}: {frame.shape}")


if __name__ == "__main__":
    main()
