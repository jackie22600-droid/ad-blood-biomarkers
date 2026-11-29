"""Project configuration helpers."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "analysis.yaml"


def load_config(path: str | Path | None = None) -> dict[str, Any]:
    """Load the analysis YAML and return a plain dictionary."""
    config_path = Path(path) if path is not None else DEFAULT_CONFIG
    with config_path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def project_path(relative: str | Path) -> Path:
    """Resolve a path relative to the project root."""
    return PROJECT_ROOT / Path(relative)


def ensure_dir(path: str | Path) -> Path:
    """Create a directory if needed and return it."""
    out = Path(path)
    out.mkdir(parents=True, exist_ok=True)
    return out
