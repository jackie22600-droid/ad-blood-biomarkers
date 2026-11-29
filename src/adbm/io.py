"""Download GEO files and parse series-matrix / platform annotation files."""

from __future__ import annotations

import gzip
import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
import requests
from tqdm import tqdm

USER_AGENT = "ad-blood-biomarkers/0.1 (academic reanalysis)"


def sha256_file(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _remote_size(url: str, timeout: int = 60) -> int | None:
    try:
        response = requests.head(
            url, timeout=timeout, allow_redirects=True, headers={"User-Agent": USER_AGENT}
        )
        response.raise_for_status()
        value = response.headers.get("Content-Length")
        return int(value) if value is not None else None
    except Exception:
        return None


def download_file(
    url: str,
    destination: str | Path,
    *,
    expected_size: int | None = None,
    retries: int = 3,
) -> dict[str, Any]:
    """Download a URL to destination with a .part file and SHA256 manifest entry."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)

    if expected_size is None:
        expected_size = _remote_size(url)

    if destination.exists():
        size = destination.stat().st_size
        if expected_size is None or size == expected_size:
            return {
                "url": url,
                "path": str(destination),
                "bytes": size,
                "sha256": sha256_file(destination),
                "skipped": True,
            }

    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        part = destination.with_suffix(destination.suffix + ".part")
        try:
            with requests.get(
                url,
                stream=True,
                timeout=(30, 600),
                headers={"User-Agent": USER_AGENT},
            ) as response:
                response.raise_for_status()
                total = int(response.headers.get("Content-Length", 0)) or None
                with part.open("wb") as handle, tqdm(
                    total=total,
                    unit="B",
                    unit_scale=True,
                    desc=destination.name,
                    leave=False,
                ) as progress:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            handle.write(chunk)
                            progress.update(len(chunk))
            part.replace(destination)
            size = destination.stat().st_size
            return {
                "url": url,
                "path": str(destination),
                "bytes": size,
                "sha256": sha256_file(destination),
                "skipped": False,
            }
        except Exception as exc:  # pragma: no cover - network dependent
            last_error = exc
            if part.exists():
                part.unlink(missing_ok=True)
            if attempt == retries:
                break
    raise RuntimeError(f"Download failed after {retries} attempts: {url}") from last_error


def extract_gpl15988_platform_table(
    url: str,
    destination: str | Path,
    *,
    timeout: tuple[int, int] = (30, 600),
) -> dict[str, Any]:
    """Stream the GPL15988 family SOFT and save only the platform table.

    The full family SOFT is large (~1.8 GB uncompressed); we stop as soon as
    the platform table ends, so only a small prefix is transferred.
    """
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    part = destination.with_suffix(destination.suffix + ".part")
    rows = 0
    in_table = False

    with requests.get(
        url, stream=True, timeout=timeout, headers={"User-Agent": USER_AGENT}
    ) as response:
        response.raise_for_status()
        with gzip.GzipFile(fileobj=response.raw) as gz, part.open(
            "w", encoding="utf-8", newline=""
        ) as out:
            for raw in gz:
                line = raw.decode("utf-8", errors="replace")
                if line.startswith("!platform_table_begin"):
                    in_table = True
                    continue
                if line.startswith("!platform_table_end"):
                    break
                if in_table:
                    out.write(line)
                    rows += 1
    if rows == 0:
        part.unlink(missing_ok=True)
        raise RuntimeError("No platform table rows were extracted from GPL15988")
    part.replace(destination)
    return {
        "url": url,
        "path": str(destination),
        "rows": rows,
        "sha256": sha256_file(destination),
    }


def _strip_quotes(value: str) -> str:
    value = value.strip()
    if len(value) >= 2 and value[0] == '"' and value[-1] == '"':
        return value[1:-1]
    return value


def parse_series_matrix(path: str | Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Parse a GEO series matrix into (expression, sample metadata, series info).

    Expression is probes x samples; metadata is samples x characteristics.
    """
    path = Path(path)
    series_info: dict[str, Any] = {}
    sample_fields: dict[str, list[str]] = {}
    characteristics: dict[str, list[str]] = {}
    gsm_ids: list[str] = []

    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!"):
                continue
            parts = line.split("\t")
            key = parts[0]
            values = [_strip_quotes(value) for value in parts[1:]]
            if key == "!Sample_geo_accession":
                gsm_ids = values
            elif key.startswith("!Sample_characteristics"):
                if not values:
                    continue
                char_key = values[0].split(":", 1)[0].strip()
                char_values = []
                for value in values:
                    char_values.append(value.split(":", 1)[1].strip() if ":" in value else "")
                characteristics[char_key] = char_values
            elif key.startswith("!Sample_"):
                sample_fields[key] = values
            elif key.startswith("!Series_"):
                series_info[key] = values[0] if len(values) == 1 else values

    if not gsm_ids:
        raise ValueError(f"No GSM IDs found in {path}")

    meta_data: dict[str, list[str]] = {}
    for key, values in sample_fields.items():
        if len(values) != len(gsm_ids):
            continue
        column = key.replace("!Sample_", "")
        # !Sample_status is the GEO release status, not the diagnosis.
        if column == "status":
            column = "sample_status"
        meta_data[column] = values
    for key, values in characteristics.items():
        if len(values) == len(gsm_ids):
            meta_data[key] = values
        else:  # pragma: no cover - malformed GEO record
            print(f"Warning: {key} has {len(values)} values for {len(gsm_ids)} samples")

    meta = pd.DataFrame(meta_data, index=pd.Index(gsm_ids, name="gsm"))
    meta.index.name = "gsm"

    expression = pd.read_csv(
        path,
        sep="\t",
        comment="!",
        index_col=0,
        low_memory=False,
    )
    expression.index.name = "probe_id"
    # GEO writes samples in the header; align to metadata order.
    expression = expression.reindex(columns=gsm_ids)
    if expression.isna().all(axis=None):
        raise ValueError(f"Expression matrix is empty in {path}")

    return expression, meta, series_info


def write_manifest(entries: list[dict[str, Any]], path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "files": entries,
    }
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return path
