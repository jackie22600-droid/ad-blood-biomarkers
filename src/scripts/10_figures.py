"""Generate manuscript and supplementary figures."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from scipy.stats import spearmanr

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402
from adbm.plots import (  # noqa: E402
    DIAGNOSIS_COLORS,
    DIAGNOSIS_ORDER,
    PALETTE,
    apply_style,
    p_stars,
    save_figure,
)

apply_style()

CONFIG = load_config()
PROCESSED = project_path(CONFIG["paths"]["data_processed"])
TABLES = project_path(CONFIG["paths"]["results_tables"])
FIGURES = ensure_dir(project_path(CONFIG["paths"]["results_figures"]))
METADATA = project_path(CONFIG["paths"]["data_metadata"])


def _diagnosis(series: pd.Series) -> pd.Series:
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
    return series.astype(str).str.strip().str.lower().map(mapping)


def _variance_explained(accession: str) -> list[float]:
    summary = json.loads((METADATA / "preprocess_summary.json").read_text(encoding="utf-8"))
    for entry in summary:
        if entry["accession"] == accession:
            return entry["pca_variance_explained"]
    return [np.nan] * 5


def figure1_design() -> None:
    fig, ax = plt.subplots(figsize=(10, 3.6))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5)
    ax.axis("off")

    boxes = [
        (
            0.2,
            2.8,
            2.25,
            1.55,
            "#e8f1fc",
            PALETTE["blue"],
            "Discovery\nGSE63060\nAD 145 | MCI 80 | CTL 104\nIllumina HT-12 v3",
        ),
        (
            2.8,
            2.8,
            2.25,
            1.55,
            "#fdf0e8",
            PALETTE["orange"],
            "Replication\nGSE63061\nAD 139 | MCI 109 | CTL 134\nIllumina HT-12 v4",
        ),
        (
            5.4,
            2.8,
            2.25,
            1.55,
            "#e6f6f2",
            PALETTE["aqua"],
            "Candidate freeze\n142 replicated\n131 early-stage\nGSE63060 + GSE63061 only",
        ),
        (
            8.0,
            2.8,
            1.8,
            1.55,
            "#f3eefc",
            PALETTE["violet"],
            "Independent validation\nGSE140829\nAD 204 | MCI 134\nCTL 249 | HT-12 v4 (nuID)",
        ),
    ]
    for x, y, width, height, face, edge, text in boxes:
        ax.add_patch(
            FancyBboxPatch(
                (x, y),
                width,
                height,
                boxstyle="round,pad=0.06,rounding_size=0.08",
                linewidth=1.1,
                edgecolor=edge,
                facecolor=face,
            )
        )
        ax.text(
            x + width / 2,
            y + height / 2,
            text,
            ha="center",
            va="center",
            fontsize=8.6,
            color=PALETTE["ink"],
            linespacing=1.45,
        )

    for start, end in [
        ((2.45, 3.58), (2.8, 3.58)),
        ((5.05, 3.58), (5.4, 3.58)),
        ((7.65, 3.58), (8.0, 3.58)),
    ]:
        ax.add_patch(
            FancyArrowPatch(
                start,
                end,
                arrowstyle="-|>",
                mutation_scale=11,
                linewidth=1.0,
                color=PALETTE["secondary"],
            )
        )

    ax.text(
        0.2,
        1.55,
        "Primary model: limma ~ diagnosis + age + sex\n"
        "Secondary: MCI vs CTL and ordinal trend\n"
        "Sensitivity: SVA, batch, APOE, cell composition",
        fontsize=8.2,
        color=PALETTE["secondary"],
        va="top",
        linespacing=1.5,
    )
    ax.text(
        5.4,
        1.55,
        "Frozen list used once for validation;\n"
        "no re-ranking with GSE140829.\n"
        "ML trained on GSE63060 + GSE63061.",
        fontsize=8.2,
        color=PALETTE["secondary"],
        va="top",
        linespacing=1.5,
    )
    ax.text(
        5.0,
        4.75,
        "Study design and analysis flow",
        ha="center",
        fontsize=11,
        fontweight="bold",
        color=PALETTE["ink"],
    )
    save_figure(fig, FIGURES / "fig1_study_design")


def figure2_pca() -> None:
    cohorts = ["GSE63060", "GSE63061", "GSE140829"]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.5))
    for ax, accession in zip(axes, cohorts):
        pca = pd.read_csv(PROCESSED / f"{accession}_pca.csv", index_col=0)
        meta = pd.read_csv(PROCESSED / f"{accession}_samples.csv", index_col=0)
        diagnosis = _diagnosis(meta.loc[pca.index, "diagnosis" if "diagnosis" in meta.columns else "status"])
        for group in DIAGNOSIS_ORDER:
            mask = diagnosis == group
            ax.scatter(
                pca.loc[mask, "PC1"],
                pca.loc[mask, "PC2"],
                s=12,
                alpha=0.72,
                linewidths=0,
                color=DIAGNOSIS_COLORS[group],
                label=group,
            )
        variance = _variance_explained(accession)
        ax.set_xlabel(f"PC1 ({variance[0] * 100:.1f}%)")
        ax.set_ylabel(f"PC2 ({variance[1] * 100:.1f}%)")
        ax.set_title(f"{accession}\nn = {pca.shape[0]}")
        ax.grid(True, alpha=0.5, linewidth=0.5)
        ax.set_axisbelow(True)
    axes[0].legend(loc="best", handletextpad=0.2)
    fig.suptitle("Global expression structure by diagnosis", fontsize=11, fontweight="bold")
    fig.tight_layout()
    save_figure(fig, FIGURES / "fig2_pca")


def _volcano(ax, table: pd.DataFrame, title: str, label_top: int = 10) -> None:
    x = table["log_fc"]
    y = -np.log10(table["adj_p_value"].clip(lower=1e-300))
    sig_up = (table["adj_p_value"] < 0.05) & (x >= 0.2)
    sig_down = (table["adj_p_value"] < 0.05) & (x <= -0.2)
    nonsig = ~(sig_up | sig_down)
    ax.scatter(x[nonsig], y[nonsig], s=5, color=PALETTE["neutral"], alpha=0.45, linewidths=0)
    ax.scatter(x[sig_down], y[sig_down], s=7, color=PALETTE["blue"], alpha=0.7, linewidths=0, label=f"Down ({sig_down.sum()})")
    ax.scatter(x[sig_up], y[sig_up], s=7, color=PALETTE["red"], alpha=0.7, linewidths=0, label=f"Up ({sig_up.sum()})")
    ax.axvline(0.2, color=PALETTE["baseline"], linestyle="--", linewidth=0.8)
    ax.axvline(-0.2, color=PALETTE["baseline"], linestyle="--", linewidth=0.8)
    ax.axhline(-np.log10(0.05), color=PALETTE["baseline"], linestyle="--", linewidth=0.8)
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10 FDR")
    ax.set_title(title)
    ax.set_ylim(top=float(y.max()) * 1.08)
    ax.grid(True, alpha=0.4, linewidth=0.5)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", handletextpad=0.2)

    top = table.loc[table["adj_p_value"].sort_values().index[:label_top]]
    texts = []
    for gene, row in top.iterrows():
        texts.append(
            ax.text(
                row["log_fc"],
                -np.log10(max(row["adj_p_value"], 1e-300)),
                str(gene),
                fontsize=6.5,
                color=PALETTE["ink"],
            )
        )
    if texts:
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color=PALETTE["secondary"], lw=0.4))


def figure3_volcano() -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    ad = pd.read_csv(TABLES / "GSE63060_AD_vs_CTL_dea.csv", index_col=0)
    mci = pd.read_csv(TABLES / "GSE63060_MCI_vs_CTL_dea.csv", index_col=0)
    _volcano(axes[0], ad, "AD vs CTL (discovery)")
    _volcano(axes[1], mci, "MCI vs CTL (discovery)")
    fig.suptitle("Differential expression in GSE63060", fontsize=11, fontweight="bold")
    fig.tight_layout()
    save_figure(fig, FIGURES / "fig3_volcano")


def figure4_concordance() -> None:
    discovery = pd.read_csv(TABLES / "GSE63060_AD_vs_CTL_dea.csv", index_col=0)
    replication = pd.read_csv(TABLES / "GSE63061_AD_vs_CTL_dea.csv", index_col=0)
    candidates = pd.read_csv(TABLES / "replicated_candidates.csv", index_col=0)
    validation_summary = json.loads(
        (METADATA / "validation_GSE140829_summary.json").read_text(encoding="utf-8")
    )

    common = discovery.index.intersection(replication.index)
    x = discovery.loc[common, "log_fc"]
    y = replication.loc[common, "log_fc"]
    candidate_mask = common.isin(candidates.index)

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(10.5, 4.0), gridspec_kw={"width_ratios": [1.35, 1]}
    )
    ax1.scatter(x[~candidate_mask], y[~candidate_mask], s=5, color=PALETTE["neutral"], alpha=0.35, linewidths=0)
    ax1.scatter(x[candidate_mask], y[candidate_mask], s=10, color=PALETTE["orange"], alpha=0.8, linewidths=0, label="Replicated candidate")
    lim = np.nanpercentile(np.abs(np.concatenate([x, y])), 99.5)
    ax1.plot([-lim, lim], [-lim, lim], color=PALETTE["secondary"], linewidth=0.8, linestyle="--")
    rho = spearmanr(x, y).statistic
    ax1.set_xlim(-lim, lim)
    ax1.set_ylim(-lim, lim)
    ax1.set_xlabel("Discovery log2 FC (GSE63060)")
    ax1.set_ylabel("Replication log2 FC (GSE63061)")
    ax1.set_title(f"Effect-size concordance\nSpearman rho = {rho:.2f}")
    ax1.grid(True, alpha=0.4, linewidth=0.5)
    ax1.set_axisbelow(True)
    ax1.legend(loc="upper left", handletextpad=0.2)

    discovery_count = int(
        ((discovery["adj_p_value"] < 0.05) & (discovery["log_fc"].abs() >= 0.2)).sum()
    )
    boxes = [
        (0.2, 6.6, 2.4, 1.35, "Discovery DEG", discovery_count, PALETTE["blue"]),
        (3.4, 6.6, 2.4, 1.35, "Replicated\n(replication + meta)", len(candidates), PALETTE["orange"]),
        (6.5, 6.6, 2.5, 1.35, "Measurable in\nGSE140829", validation_summary["n_measured"], PALETTE["aqua"]),
        (7.4, 4.35, 2.4, 1.35, "Nominal model", validation_summary["n_nominally_validated"], PALETTE["violet"]),
        (7.4, 1.95, 2.4, 1.35, "Batch-adjusted\nmodel", validation_summary["n_validated_batch_adjusted"], PALETTE["red"]),
    ]
    ax2.set_xlim(0, 10)
    ax2.set_ylim(0, 10)
    ax2.axis("off")
    for x, y, width, height, label, value, color in boxes:
        ax2.add_patch(
            FancyBboxPatch(
                (x, y),
                width,
                height,
                boxstyle="round,pad=0.05,rounding_size=0.08",
                linewidth=1.2,
                edgecolor=color,
                facecolor=color,
                alpha=0.18,
            )
        )
        ax2.text(
            x + width / 2,
            y + height * 0.62,
            f"{value}",
            ha="center",
            va="center",
            fontsize=13,
            fontweight="bold",
            color=PALETTE["ink"],
        )
        ax2.text(
            x + width / 2,
            y + height * 0.23,
            label,
            ha="center",
            va="center",
            fontsize=7.6,
            color=PALETTE["secondary"],
            linespacing=1.1,
        )
    arrows = [
        ((2.6, 7.27), (3.4, 7.27)),
        ((5.8, 7.27), (6.5, 7.27)),
        ((7.75, 6.6), (8.55, 5.7)),
        ((7.75, 6.6), (8.55, 3.3)),
    ]
    for start, end in arrows:
        ax2.add_patch(
            FancyArrowPatch(
                start,
                end,
                arrowstyle="-|>",
                mutation_scale=10,
                linewidth=0.9,
                color=PALETTE["secondary"],
            )
        )
    ax2.text(5.0, 9.25, "Candidate attrition from the 482 discovery DEGs", ha="center", fontsize=9)
    ax2.text(
        8.6,
        3.8,
        f"overlap = {validation_summary['n_overlap_nominal_batch']}",
        ha="center",
        fontsize=7.5,
        color=PALETTE["secondary"],
    )
    ax2.text(
        8.6,
        1.2,
        "alternative validation models",
        ha="center",
        fontsize=7.2,
        color=PALETTE["secondary"],
    )
    fig.tight_layout()
    save_figure(fig, FIGURES / "fig4_concordance")


def figure5_candidates() -> None:
    candidates = pd.read_csv(TABLES / "replicated_candidates.csv", index_col=0)
    top = candidates.head(25).index.tolist()
    cohorts = ["GSE63060", "GSE63061", "GSE140829"]
    heat = []
    columns = []
    for accession in cohorts:
        expression = pd.read_parquet(PROCESSED / f"{accession}_gene_expr.parquet")
        meta = pd.read_csv(PROCESSED / f"{accession}_samples.csv", index_col=0)
        diagnosis = _diagnosis(meta["diagnosis" if "diagnosis" in meta.columns else "status"])
        common = [gene for gene in top if gene in expression.index]
        frame = expression.loc[common].T
        frame = (frame - frame.mean()) / frame.std(ddof=1)
        frame = frame.loc[diagnosis.isin(["AD", "MCI", "CTL"])]
        frame["diagnosis"] = diagnosis.loc[frame.index]
        means = frame.groupby("diagnosis").mean().T
        for group in ["CTL", "MCI", "AD"]:
            if group in means.columns:
                heat.append(means[group])
                columns.append(f"{accession}\n{group}")
    heat_frame = pd.concat(heat, axis=1)
    heat_frame.columns = columns
    heat_frame = heat_frame.reindex(top).fillna(0)

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12, 6.2), gridspec_kw={"width_ratios": [1.2, 1]}
    )
    image = ax1.imshow(heat_frame.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-1.2, vmax=1.2)
    ax1.set_yticks(range(len(heat_frame.index)), heat_frame.index, fontsize=7)
    ax1.set_xticks(range(len(heat_frame.columns)), [c.replace("\n", " ") for c in heat_frame.columns], rotation=55, ha="right", fontsize=7)
    ax1.set_title("Top replicated candidates: mean z-score by group")
    fig.colorbar(image, ax=ax1, fraction=0.025, pad=0.02, label="mean z-score")

    validation = pd.read_csv(TABLES / "GSE140829_AD_vs_CTL_dea.csv", index_col=0)
    forest_genes = candidates.head(15).index.tolist()
    y_positions = np.arange(len(forest_genes))[::-1]
    cohort_specs = [
        ("GSE63060", pd.read_csv(TABLES / "GSE63060_AD_vs_CTL_dea.csv", index_col=0), PALETTE["blue"], -0.22),
        ("GSE63061", pd.read_csv(TABLES / "GSE63061_AD_vs_CTL_dea.csv", index_col=0), PALETTE["orange"], 0.0),
        ("GSE140829", validation, PALETTE["aqua"], 0.22),
    ]
    for label, table, color, offset in cohort_specs:
        present = [gene for gene in forest_genes if gene in table.index]
        positions = [y_positions[forest_genes.index(gene)] + offset for gene in present]
        effects = table.loc[present, "log_fc"].to_numpy()
        errors = 1.96 * table.loc[present, "se_raw"].to_numpy()
        ax2.errorbar(
            effects,
            positions,
            xerr=errors,
            fmt="o",
            markersize=3.5,
            linewidth=0.9,
            color=color,
            ecolor=color,
            label=label,
            alpha=0.85,
        )
    ax2.axvline(0, color=PALETTE["secondary"], linewidth=0.8)
    ax2.set_yticks(y_positions, forest_genes, fontsize=7)
    ax2.set_xlabel("log2 fold change (AD vs CTL, 95% CI)")
    ax2.set_title("Effect sizes across cohorts")
    ax2.grid(True, axis="x", alpha=0.4, linewidth=0.5)
    ax2.set_axisbelow(True)
    ax2.legend(loc="lower right", handletextpad=0.2)
    fig.tight_layout()
    save_figure(fig, FIGURES / "fig5_candidates")


def figure6_roc() -> None:
    predictions = pd.read_csv(TABLES / "ml_predictions_GSE140829.csv", index_col=0)
    benchmarks = pd.read_csv(TABLES / "ml_benchmarks_GSE140829.csv")
    performance = pd.read_csv(TABLES / "ml_performance.csv")
    diagnosis = predictions["diagnosis"]

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6))
    for ax, positive in zip(axes[:2], ["AD", "MCI"]):
        mask = diagnosis.isin([positive, "CTL"])
        y = (diagnosis.loc[mask] == positive).astype(int)
        for column, label, color in [
            ("prob_panel", "Top-20 panel", PALETTE["blue"]),
            ("signature_score", "Signature score", PALETTE["orange"]),
        ]:
            from sklearn.metrics import roc_curve, roc_auc_score

            valid = mask & predictions[column].notna()
            y_valid = (diagnosis.loc[valid] == positive).astype(int)
            probabilities = predictions.loc[valid, column]
            fpr, tpr, _ = roc_curve(y_valid, probabilities)
            auc = roc_auc_score(y_valid, probabilities)
            ax.plot(fpr, tpr, color=color, linewidth=1.5, label=f"{label} (AUC {auc:.2f})")
        ax.plot([0, 1], [0, 1], color=PALETTE["baseline"], linewidth=0.8, linestyle="--")
        ax.set_xlabel("1 - specificity")
        ax.set_ylabel("Sensitivity")
        ax.set_title(f"{positive} vs CTL (GSE140829)")
        ax.legend(loc="lower right", handletextpad=0.2)
        ax.grid(True, alpha=0.4, linewidth=0.5)
        ax.set_axisbelow(True)
        benchmark = benchmarks.loc[
            (benchmarks["model"] == "APOE_age_sex")
            & (benchmarks["contrast"] == f"{positive}_vs_CTL"),
            "auc",
        ]
        if len(benchmark):
            ax.text(
                0.02,
                0.02,
                f"APOE + age + sex AUC {benchmark.iloc[0]:.2f}",
                transform=ax.transAxes,
                fontsize=7,
                color=PALETTE["secondary"],
            )

    ax = axes[2]
    for group in DIAGNOSIS_ORDER:
        subset = predictions.loc[diagnosis == group, "signature_score"]
        ax.boxplot(
            subset.dropna(),
            positions=[DIAGNOSIS_ORDER.index(group)],
            widths=0.5,
            patch_artist=True,
            boxprops=dict(facecolor=DIAGNOSIS_COLORS[group], alpha=0.5, linewidth=0.7),
            medianprops=dict(color=PALETTE["ink"], linewidth=1.1),
            whiskerprops=dict(color=PALETTE["secondary"], linewidth=0.7),
            capprops=dict(color=PALETTE["secondary"], linewidth=0.7),
        )
    ax.set_xticks(range(len(DIAGNOSIS_ORDER)), DIAGNOSIS_ORDER)
    ax.set_ylabel("Signature score")
    ax.set_title("Signature score by diagnosis")
    ax.grid(True, axis="y", alpha=0.4, linewidth=0.5)
    ax.set_axisbelow(True)
    fig.suptitle("External validation of the transcriptomic classifier", fontsize=11, fontweight="bold")
    fig.tight_layout()
    save_figure(fig, FIGURES / "fig6_roc")


def supplementary_enrichment() -> None:
    frames = []
    for contrast in ["AD"]:
        for direction, color in [("up", PALETTE["red"]), ("down", PALETTE["blue"])]:
            path = TABLES / f"enrichment_{contrast}_{direction}.csv"
            if not path.exists():
                continue
            frame = pd.read_csv(path)
            frame = frame.sort_values("Adjusted P-value").head(10)
            frame["direction"] = direction
            frame["color"] = color
            frames.append(frame)
    if not frames:
        return
    frame = pd.concat(frames)
    frame["neglog10"] = -np.log10(frame["Adjusted P-value"].clip(lower=1e-300))
    frame = frame.sort_values("neglog10").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(8, 5))
    for direction, color in [("up", PALETTE["red"]), ("down", PALETTE["blue"])]:
        subset = frame[frame["direction"] == direction]
        ax.scatter(
            subset["neglog10"],
            subset.index,
            s=subset["Overlap"].str.split("/").str[0].astype(float) * 2,
            color=color,
            alpha=0.75,
            label=f"{direction}-regulated",
            linewidths=0,
        )
    ax.set_yticks(range(len(frame)), frame["Term"].str.replace(r" \(GO:.*\)$", "", regex=True), fontsize=7)
    ax.set_xlabel("-log10 adjusted P")
    ax.set_title("Top enriched terms in discovery AD DEGs")
    ax.legend(loc="lower right")
    ax.grid(True, axis="x", alpha=0.4, linewidth=0.5)
    ax.set_axisbelow(True)
    fig.tight_layout()
    save_figure(fig, FIGURES / "figS1_enrichment")


def supplementary_boxplots() -> None:
    candidates = pd.read_csv(TABLES / "replicated_candidates.csv", index_col=0)
    genes = candidates.head(6).index.tolist()
    frames = []
    for accession in ["GSE63060", "GSE63061", "GSE140829"]:
        expression = pd.read_parquet(PROCESSED / f"{accession}_gene_expr.parquet")
        meta = pd.read_csv(PROCESSED / f"{accession}_samples.csv", index_col=0)
        diagnosis = _diagnosis(meta["diagnosis" if "diagnosis" in meta.columns else "status"])
        for gene in genes:
            if gene not in expression.index:
                continue
            frames.append(
                pd.DataFrame(
                    {
                        "cohort": accession,
                        "gene": gene,
                        "diagnosis": diagnosis,
                        "expression": expression.loc[gene],
                    }
                )
            )
    long = pd.concat(frames).dropna()
    fig, axes = plt.subplots(2, 3, figsize=(10, 5.6))
    for ax, gene in zip(axes.ravel(), genes):
        subset = long[long["gene"] == gene]
        positions = []
        labels = []
        data = []
        colors = []
        for cohort_index, accession in enumerate(["GSE63060", "GSE63061", "GSE140829"]):
            for group_index, group in enumerate(DIAGNOSIS_ORDER):
                values = subset.loc[(subset["cohort"] == accession) & (subset["diagnosis"] == group), "expression"]
                if len(values):
                    data.append(values.values)
                    positions.append(cohort_index * 4 + group_index)
                    labels.append(group if cohort_index == 0 else "")
                    colors.append(DIAGNOSIS_COLORS[group])
        box = ax.boxplot(
            data,
            positions=positions,
            widths=0.8,
            patch_artist=True,
            medianprops=dict(color=PALETTE["ink"], linewidth=0.9),
            whiskerprops=dict(color=PALETTE["secondary"], linewidth=0.6),
            capprops=dict(color=PALETTE["secondary"], linewidth=0.6),
            flierprops=dict(marker="o", markersize=1.5, markerfacecolor=PALETTE["secondary"], markeredgewidth=0),
        )
        for patch, color in zip(box["boxes"], colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.6)
            patch.set_linewidth(0.6)
        ax.set_xticks([1, 5, 9], ["GSE63060", "GSE63061", "GSE140829"], fontsize=7)
        ax.set_title(gene, fontsize=9)
        ax.set_ylabel("log2 expression")
        ax.grid(True, axis="y", alpha=0.4, linewidth=0.5)
        ax.set_axisbelow(True)
    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=DIAGNOSIS_COLORS[group], alpha=0.6)
        for group in DIAGNOSIS_ORDER
    ]
    fig.legend(handles, DIAGNOSIS_ORDER, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.01))
    fig.tight_layout()
    save_figure(fig, FIGURES / "figS2_candidate_boxplots")


def supplementary_cell_composition() -> None:
    frames = []
    for accession in ["GSE63060", "GSE63061", "GSE140829"]:
        frame = pd.read_csv(TABLES / f"{accession}_cell_composition.csv")
        frame["cohort"] = accession
        frames.append(frame)
    table = pd.concat(frames)
    pivot = table.pivot(index="cell_type", columns="cohort", values="AD_beta")[
        ["GSE63060", "GSE63061", "GSE140829"]
    ]
    fdr = table.pivot(index="cell_type", columns="cohort", values="AD_fdr")[
        ["GSE63060", "GSE63061", "GSE140829"]
    ]
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    image = ax.imshow(pivot.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-0.04, vmax=0.04)
    ax.set_xticks(range(pivot.shape[1]), pivot.columns)
    ax.set_yticks(range(pivot.shape[0]), pivot.index, fontsize=8)
    for row in range(pivot.shape[0]):
        for column in range(pivot.shape[1]):
            stars = p_stars(float(fdr.iloc[row, column]))
            if stars:
                ax.text(column, row, stars, ha="center", va="center", fontsize=9, color=PALETTE["ink"])
    ax.set_title("Leukocyte composition: AD vs CTL (adjusted beta)")
    fig.colorbar(image, ax=ax, fraction=0.04, pad=0.03, label="AD beta (ssGSEA NES)")
    fig.tight_layout()
    save_figure(fig, FIGURES / "figS3_cell_composition")


def main() -> None:
    figure1_design()
    figure2_pca()
    figure3_volcano()
    figure4_concordance()
    figure5_candidates()
    figure6_roc()
    supplementary_enrichment()
    supplementary_boxplots()
    supplementary_cell_composition()
    print(f"Figures written to {FIGURES}")


if __name__ == "__main__":
    main()
