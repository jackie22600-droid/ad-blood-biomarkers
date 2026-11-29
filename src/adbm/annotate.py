"""Parse GEO platform annotation tables and normalize probe-to-gene mappings."""

from __future__ import annotations

import gzip
import io
from pathlib import Path

import pandas as pd

SYMBOL_COLUMNS = (
    "gene symbol",
    "gene_symbol",
    "symbol",
    "genesymbol",
    "gene",
)
ENTREZ_COLUMNS = (
    "gene id",
    "gene_id",
    "entrez_gene_id",
    "entrez id",
    "entrezgene",
)
MISSING_VALUES = {"", "na", "nan", "none", "---", "--"}


def _read_annotation_table(path: Path) -> pd.DataFrame:
    """Read an Illumina .annot.gz or a plain platform table TSV."""
    if path.suffix.lower() == ".tsv":
        return pd.read_csv(path, sep="\t", dtype=str, low_memory=False)

    opener = gzip.open if path.suffix.lower() == ".gz" else open
    header: str | None = None
    rows: list[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:  # type: ignore[arg-type]
        in_table = False
        for line in handle:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            line = line.rstrip("\n")
            if header is None:
                header = line
            else:
                rows.append(line)
    if header is None:
        raise ValueError(f"No platform table found in {path}")
    return pd.read_csv(io.StringIO("\n".join([header, *rows])), sep="\t", dtype=str)


def _find_column(columns: list[str], candidates: tuple[str, ...]) -> str | None:
    lookup = {column.strip().lower(): column for column in columns}
    for candidate in candidates:
        if candidate in lookup:
            return lookup[candidate]
    return None


def _clean_symbol(value: object) -> tuple[str | None, bool]:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None, False
    text = str(value).strip()
    if text.lower() in MISSING_VALUES:
        return None, False
    ambiguous = "///" in text
    symbol = text.split("///")[0].strip()
    if symbol.lower() in MISSING_VALUES:
        return None, ambiguous
    return symbol, ambiguous


def read_platform_annotation(path: str | Path) -> pd.DataFrame:
    """Return probe_id, gene_symbol, gene_symbol_key, entrez_id, ambiguous_symbol."""
    path = Path(path)
    table = _read_annotation_table(path)
    columns = list(table.columns)

    id_column = _find_column(columns, ("id", "probe id", "probe_id", "illumina_id"))
    if id_column is None:
        raise ValueError(f"No probe ID column in {path}: {columns[:8]}")

    symbol_column = _find_column(columns, SYMBOL_COLUMNS)
    entrez_column = _find_column(columns, ENTREZ_COLUMNS)

    out = pd.DataFrame({"probe_id": table[id_column].astype(str).str.strip()})
    if symbol_column is None:
        out["gene_symbol"] = None
        out["ambiguous_symbol"] = False
    else:
        cleaned = table[symbol_column].map(_clean_symbol)
        out["gene_symbol"] = [item[0] for item in cleaned]
        out["ambiguous_symbol"] = [item[1] for item in cleaned]

    if entrez_column is None:
        out["entrez_id"] = None
    else:
        out["entrez_id"] = (
            table[entrez_column]
            .astype(str)
            .str.strip()
            .replace({"": None, "nan": None, "NA": None, "---": None})
        )

    out["gene_symbol_key"] = out["gene_symbol"].str.upper()
    out = out.drop_duplicates("probe_id").reset_index(drop=True)
    return out


def mapping_summary(expression_probes: pd.Index, annotation: pd.DataFrame) -> dict[str, object]:
    """Summarize how many expression probes map to a gene symbol."""
    probes = pd.Index(expression_probes.astype(str), name="probe_id")
    mapped = annotation.dropna(subset=["gene_symbol"]).set_index("probe_id")
    common = probes.intersection(mapped.index)
    n_mapped = len(common)
    n_total = len(probes)
    n_genes = mapped.loc[common, "gene_symbol"].nunique()
    return {
        "n_probes_in_expression": int(n_total),
        "n_probes_in_annotation": int(len(mapped)),
        "n_probes_intersecting": int(n_mapped),
        "mapping_rate": round(n_mapped / n_total, 4) if n_total else None,
        "n_unique_genes": int(n_genes),
        "n_ambiguous_symbols": int(annotation["ambiguous_symbol"].sum()),
    }
