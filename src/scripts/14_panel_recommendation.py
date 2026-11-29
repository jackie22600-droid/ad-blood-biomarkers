"""Rank and document a qPCR/targeted panel from the frozen candidates."""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

TABLES = PROJECT_ROOT / "results" / "tables"
PROCESSED = PROJECT_ROOT / "data" / "processed"

# (candidate-table symbol, display symbol, direction, axis, rationale)
CORE = [
    ("SORL1", "SORL1", "Up", "AD risk / endosomal trafficking", "Known AD risk gene; strong validation and MCI signal."),
    ("ITGAX", "ITGAX", "Up", "Myeloid / dendritic", "Integrin alpha X; myeloid antigen presentation."),
    ("SLC11A1", "SLC11A1", "Up", "Macrophage activation", "NRAMP1; innate immune metal transport."),
    ("TCIRG1", "TCIRG1", "Up", "Lysosomal V-ATPase / immune", "Lysosomal acidification; immune regulation."),
    ("DYSF", "DYSF", "Up", "Monocyte membrane repair", "Dysferlin; strongest validation p among up-regulated genes."),
    ("CRISPLD2", "CRISPLD2", "Up", "Inflammatory secreted protein", "Strong validation and batch robustness."),
    ("NDUFA1", "NDUFA1", "Down", "Mitochondrial complex I", "Strong effect and validation."),
    ("NDUFS5", "NDUFS5", "Down", "Mitochondrial complex I", "Strong effect and validation."),
    ("ATP5I", "ATP5ME", "Down", "Mitochondrial complex V", "Former HGNC symbol ATP5I; strong validation."),
    ("TOMM7", "TOMM7", "Down", "Mitochondrial import", "Strong effect and validation."),
    ("RPS25", "RPS25", "Down", "40S ribosome", "Strong validation and batch robustness."),
    ("RPL35", "RPL35", "Down", "60S ribosome", "Strong validation and batch robustness."),
    ("EIF3E", "EIF3E", "Down", "Translation initiation", "Strong validation; translation axis."),
    ("ZMAT2", "ZMAT2", "Down", "Spliceosome / RNA metabolism", "Strong validation; RNA-processing axis."),
    ("GIMAP7", "GIMAP7", "Down", "Lymphocyte GTPase", "Strong validation; lymphoid axis."),
    ("FCER1A", "FCER1A", "Down", "Dendritic cell marker", "Strong validation; cell-composition interpretation."),
]

BACKUP = [
    ("COX6C", "COX6C", "Down", "Mitochondrial complex IV", "Validation p = 0.0016; batch p = 0.022."),
    ("UQCRH", "UQCRH", "Down", "Mitochondrial complex III", "Strong batch robustness; validation p = 0.044."),
    ("PFDN5", "PFDN5", "Down", "Chaperone / proteostasis", "Strong validation and batch robustness."),
    ("DNAJA1", "DNAJA1", "Down", "Heat-shock / proteostasis", "Strong validation and batch robustness."),
    ("RPL4", "RPL4", "Down", "60S ribosome", "Strong validation and batch robustness."),
    ("MYADM", "MYADM", "Up", "Myeloid", "Validation p = 0.0016; batch p = 0.0065."),
    ("LPAR2", "LPAR2", "Up", "Lysophosphatidic acid receptor", "Validation p = 0.005; batch p = 0.026."),
    ("NBEAL2", "NBEAL2", "Up", "Platelet / megakaryocyte", "Validation p = 0.0033; batch p = 0.0057."),
]

DEPRIORITIZE = [
    ("ATP5EP2", "Pseudogene (ATP5F1EP2); poor qPCR specificity."),
    ("UQCRBP1", "Pseudogene-like; not a stable HGNC protein-coding symbol."),
    ("PPIAL4A", "Pseudogene-like; poor qPCR specificity."),
    ("RPL36AL", "Many processed pseudogenes; use only with exon-junction primers and BLAST."),
    ("RPS27A", "Ubiquitin-ribosomal fusion with many pseudogenes; primer design risk."),
    ("HSP90AA1", "Multiple pseudogenes/paralogs; primer design risk."),
    ("RPS4X", "X-linked; sex effects complicate interpretation."),
    ("CFLAR", "Validation one-sided p = 0.46; not robust in GSE140829."),
    ("CYP4F3", "Validation p = 0.10; MCI meta FDR = 0.85."),
    ("ATP6V1D", "Validation p = 0.34; batch p = 0.49."),
    ("ATP6V1E1", "Validation p = 0.20; batch p = 0.38."),
    ("NDUFB3", "Validation p = 0.12; batch p = 0.26."),
    ("CLC", "Validation p = 0.20."),
    ("ANXA1", "Validation p = 0.081; batch p = 0.38."),
    ("GZMA", "Validation p = 0.24."),
    ("MYL6", "Validation p = 0.11; batch p = 0.29."),
]


def main() -> None:
    candidates = pd.read_csv(TABLES / "replicated_candidates.csv", index_col=0)
    validation = pd.read_csv(TABLES / "validation_AD_GSE140829.csv", index_col=0)
    batch = pd.read_csv(TABLES / "validation_AD_GSE140829_batch_adjusted.csv", index_col=0)
    expression = {}
    for accession in ["GSE63060", "GSE63061", "GSE140829"]:
        expression[accession] = pd.read_parquet(
            PROCESSED / f"{accession}_gene_expr.parquet"
        ).mean(axis=1)

    rows = []
    for symbol, display, direction, axis, rationale in CORE + BACKUP:
        stats = candidates.loc[symbol]
        rows.append(
            {
                "Tier": "Core" if any(item[0] == symbol for item in CORE) else "Backup",
                "Gene": display,
                "Direction": direction,
                "Axis": axis,
                "Meta log2FC": stats["meta_beta_fe"],
                "Meta FDR": stats["meta_fdr_fe"],
                "Validation log2FC": validation.loc[symbol, "logfc"] if symbol in validation.index else float("nan"),
                "Validation one-sided P": validation.loc[symbol, "p_one_sided"] if symbol in validation.index else float("nan"),
                "Batch-adjusted P": batch.loc[symbol, "p_one_sided"] if symbol in batch.index else float("nan"),
                "MCI meta FDR": stats["mci_meta_fdr"],
                "Mean expression": float(
                    pd.Series(
                        [expression[accession].get(symbol, float("nan")) for accession in expression]
                    ).mean()
                ),
                "Rationale": rationale,
            }
        )
    frame = pd.DataFrame(rows)
    frame.to_csv(TABLES / "panel_recommendation.csv", index=False)
    display_frame = frame.copy()
    for column in ["Meta log2FC", "Validation log2FC", "Mean expression"]:
        display_frame[column] = display_frame[column].map(lambda value: f"{value:.3f}")
    for column in ["Meta FDR", "Validation one-sided P", "Batch-adjusted P", "MCI meta FDR"]:
        display_frame[column] = display_frame[column].map(
            lambda value: f"{value:.2e}" if pd.notna(value) else ""
        )
    (TABLES / "panel_recommendation.md").write_text(
        display_frame.to_markdown(index=False), encoding="utf-8"
    )

    deprioritized = pd.DataFrame(DEPRIORITIZE, columns=["Gene", "Reason to deprioritize"])
    deprioritized.to_csv(TABLES / "panel_deprioritized.csv", index=False)

    print(display_frame.to_string(index=False))
    print("\nDeprioritized:")
    print(deprioritized.to_string(index=False))


if __name__ == "__main__":
    main()
