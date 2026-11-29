"""Freeze replicated candidate biomarkers using GSE63060 + GSE63061 only.

GSE140829 must not be analyzed here or used for ranking.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402
from adbm.meta import fixed_effect_meta  # noqa: E402


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git_commit() -> str | None:
    try:
        result = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=PROJECT_ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        return result.stdout.strip()
    except Exception:
        return None


def main() -> None:
    config = load_config()
    tables_dir = ensure_dir(project_path(config["paths"]["results_tables"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))

    tables = {
        "GSE63060_AD": tables_dir / "GSE63060_AD_vs_CTL_dea.csv",
        "GSE63061_AD": tables_dir / "GSE63061_AD_vs_CTL_dea.csv",
        "GSE63060_MCI": tables_dir / "GSE63060_MCI_vs_CTL_dea.csv",
        "GSE63061_MCI": tables_dir / "GSE63061_MCI_vs_CTL_dea.csv",
        "GSE63060_trend": tables_dir / "GSE63060_ordinal_trend.csv",
        "GSE63061_trend": tables_dir / "GSE63061_ordinal_trend.csv",
    }
    frames = {key: pd.read_csv(path, index_col=0) for key, path in tables.items()}

    discovery = frames["GSE63060_AD"]
    replication = frames["GSE63061_AD"]
    meta = fixed_effect_meta({"GSE63060": discovery, "GSE63061": replication})

    common = discovery.index.intersection(replication.index)
    same_direction = (discovery.loc[common, "log_fc"] * replication.loc[common, "log_fc"]) > 0
    discovery_deg = (
        (discovery.loc[common, "adj_p_value"] < config["thresholds"]["discovery_fdr"])
        & (
            discovery.loc[common, "log_fc"].abs()
            >= config["thresholds"]["discovery_abs_logfc"]
        )
    )
    replication_ok = (
        same_direction
        & ((replication.loc[common, "p_value"] / 2) < config["thresholds"]["replication_p_one_sided"])
        & (
            replication.loc[common, "log_fc"].abs()
            >= config["thresholds"]["replication_abs_logfc"]
        )
    )
    meta_ok = meta.loc[common, "meta_fdr_fe"] < config["thresholds"]["meta_fdr"]
    selected = common[discovery_deg & replication_ok & meta_ok]

    candidates = pd.DataFrame(index=selected)
    candidates.index.name = "gene_symbol"
    candidates["discovery_logfc"] = discovery.loc[selected, "log_fc"]
    candidates["discovery_p"] = discovery.loc[selected, "p_value"]
    candidates["discovery_fdr"] = discovery.loc[selected, "adj_p_value"]
    candidates["discovery_ave_expr"] = discovery.loc[selected, "ave_expr"]
    candidates["replication_logfc"] = replication.loc[selected, "log_fc"]
    candidates["replication_p_two_sided"] = replication.loc[selected, "p_value"]
    candidates["replication_p_one_sided"] = replication.loc[selected, "p_value"] / 2
    candidates["replication_fdr"] = replication.loc[selected, "adj_p_value"]
    for column in (
        "meta_beta_fe",
        "meta_se_fe",
        "meta_p_fe",
        "meta_fdr_fe",
        "meta_beta_re",
        "meta_p_re",
        "I2_percent",
        "tau2",
    ):
        candidates[column] = meta.loc[selected, column]

    mci_discovery = frames["GSE63060_MCI"]
    mci_replication = frames["GSE63061_MCI"]
    mci_meta = fixed_effect_meta({"GSE63060": mci_discovery, "GSE63061": mci_replication})
    mci_common = mci_discovery.index.intersection(mci_replication.index)

    for gene in selected:
        candidates.loc[gene, "mci_discovery_logfc"] = (
            mci_discovery.loc[gene, "log_fc"] if gene in mci_discovery.index else float("nan")
        )
        candidates.loc[gene, "mci_discovery_p"] = (
            mci_discovery.loc[gene, "p_value"] if gene in mci_discovery.index else float("nan")
        )
        candidates.loc[gene, "mci_replication_logfc"] = (
            mci_replication.loc[gene, "log_fc"] if gene in mci_replication.index else float("nan")
        )
        candidates.loc[gene, "mci_replication_p"] = (
            mci_replication.loc[gene, "p_value"] if gene in mci_replication.index else float("nan")
        )
        if gene in mci_meta.index:
            candidates.loc[gene, "mci_meta_beta"] = mci_meta.loc[gene, "meta_beta_fe"]
            candidates.loc[gene, "mci_meta_p"] = mci_meta.loc[gene, "meta_p_fe"]
            candidates.loc[gene, "mci_meta_fdr"] = mci_meta.loc[gene, "meta_fdr_fe"]
        else:
            candidates.loc[gene, ["mci_meta_beta", "mci_meta_p", "mci_meta_fdr"]] = float("nan")

    trend_discovery = frames["GSE63060_trend"]
    trend_replication = frames["GSE63061_trend"]
    candidates["trend_discovery_logfc"] = trend_discovery.reindex(selected)["log_fc"].to_numpy()
    candidates["trend_discovery_p"] = trend_discovery.reindex(selected)["p_value"].to_numpy()
    candidates["trend_replication_logfc"] = trend_replication.reindex(selected)["log_fc"].to_numpy()
    candidates["trend_replication_p"] = trend_replication.reindex(selected)["p_value"].to_numpy()

    mci_same_direction = (
        (candidates["mci_discovery_logfc"] * candidates["discovery_logfc"]) > 0
    ) & ((candidates["mci_replication_logfc"] * candidates["replication_logfc"]) > 0)
    mci_signal = (
        mci_same_direction
        & (candidates["mci_meta_fdr"] < config["thresholds"]["mci_p"])
        & (candidates["mci_meta_beta"].abs() >= config["thresholds"]["mci_abs_logfc"])
    )
    trend_same_direction = (
        (candidates["trend_discovery_logfc"] * candidates["discovery_logfc"]) > 0
    ) & ((candidates["trend_replication_logfc"] * candidates["replication_logfc"]) > 0)
    trend_signal = (
        trend_same_direction
        & (candidates["trend_discovery_p"] < config["thresholds"]["ordinal_trend_p"])
        & (candidates["trend_replication_p"] < config["thresholds"]["ordinal_trend_p"])
    )
    candidates["mci_same_direction"] = mci_same_direction
    candidates["mci_signal"] = mci_signal
    candidates["ordinal_trend_signal"] = trend_signal
    candidates["early_candidate"] = mci_signal & trend_signal
    candidates = candidates.sort_values("meta_p_fe")

    candidates_path = tables_dir / "replicated_candidates.csv"
    candidates.to_csv(candidates_path, encoding="utf-8")

    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "git_commit": git_commit(),
        "cohorts_used_for_selection": ["GSE63060", "GSE63061"],
        "held_out_validation": "GSE140829",
        "criteria": {
            "discovery_fdr": config["thresholds"]["discovery_fdr"],
            "discovery_abs_logfc": config["thresholds"]["discovery_abs_logfc"],
            "replication_p_one_sided": config["thresholds"]["replication_p_one_sided"],
            "replication_abs_logfc": config["thresholds"]["replication_abs_logfc"],
            "meta_fdr": config["thresholds"]["meta_fdr"],
            "mci_p": config["thresholds"]["mci_p"],
            "mci_abs_logfc": config["thresholds"]["mci_abs_logfc"],
            "ordinal_trend_p": config["thresholds"]["ordinal_trend_p"],
        },
        "n_discovery_genes": int(discovery.shape[0]),
        "n_replication_genes": int(replication.shape[0]),
        "n_candidates_replicated": int(candidates.shape[0]),
        "n_early_candidates": int(candidates["early_candidate"].sum()),
        "input_sha256": {key: sha256(path) for key, path in tables.items()},
        "candidate_table_sha256": sha256(candidates_path),
        "python": sys.version,
    }
    manifest_path = metadata_dir / "candidate_freeze_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    print(json.dumps(manifest, indent=2, ensure_ascii=False))
    print(f"\nCandidate table: {candidates_path}")
    print(candidates.head(15)[
        ["discovery_logfc", "replication_logfc", "meta_beta_fe", "meta_fdr_fe", "mci_meta_fdr", "early_candidate"]
    ].to_string())


if __name__ == "__main__":
    main()
