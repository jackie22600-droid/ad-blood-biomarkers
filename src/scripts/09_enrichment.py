"""GO/KEGG/Reactome over-representation analysis for discovery DEGs."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from adbm.config import ensure_dir, load_config, project_path  # noqa: E402

LIBRARIES = [
    "GO_Biological_Process_2023",
    "GO_Cellular_Component_2023",
    "GO_Molecular_Function_2023",
    "KEGG_2021_Human",
    "Reactome_2022",
]

CONTRASTS = {
    "AD": "GSE63060_AD_vs_CTL_dea.csv",
    "MCI": "GSE63060_MCI_vs_CTL_dea.csv",
}


def main() -> None:
    import gseapy as gp

    config = load_config()
    tables_dir = ensure_dir(project_path(config["paths"]["results_tables"]))
    metadata_dir = ensure_dir(project_path(config["paths"]["data_metadata"]))
    summaries = []

    for contrast, filename in CONTRASTS.items():
        table = pd.read_csv(tables_dir / filename, index_col=0)
        significant = table.loc[
            (table["adj_p_value"] < config["thresholds"]["discovery_fdr"])
            & (table["log_fc"].abs() >= config["thresholds"]["discovery_abs_logfc"])
        ]
        for direction, genes in (
            ("up", significant.index[significant["log_fc"] > 0].tolist()),
            ("down", significant.index[significant["log_fc"] < 0].tolist()),
        ):
            if len(genes) < 5:
                continue
            print(f"{contrast} {direction}: {len(genes)} genes")
            enrichment = gp.enrichr(
                gene_list=genes,
                gene_sets=LIBRARIES,
                organism="human",
                outdir=None,
            )
            results = enrichment.results.copy()
            results["contrast"] = contrast
            results["direction"] = direction
            results["n_input_genes"] = len(genes)
            out_path = tables_dir / f"enrichment_{contrast}_{direction}.csv"
            results.to_csv(out_path, index=False)
            top = results.sort_values("Adjusted P-value").head(10)
            summaries.append(
                {
                    "contrast": contrast,
                    "direction": direction,
                    "n_genes": len(genes),
                    "top_terms": top[["Gene_set", "Term", "Adjusted P-value", "Overlap"]]
                    .to_dict(orient="records"),
                    "output": str(out_path),
                }
            )

    (metadata_dir / "enrichment_summary.json").write_text(
        json.dumps(summaries, indent=2, ensure_ascii=False, default=float),
        encoding="utf-8",
    )
    print("Enrichment summaries written.")


if __name__ == "__main__":
    main()
