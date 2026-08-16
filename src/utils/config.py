"""Configuration loading. Single source of truth for paths and thresholds."""

from __future__ import annotations

import functools
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = REPO_ROOT / "config.yaml"


@functools.lru_cache(maxsize=1)
def load_config(path: Path | None = None) -> dict[str, Any]:
    """Load config.yaml once and cache it."""
    cfg_path = path or CONFIG_PATH
    with open(cfg_path, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def resolve_path(key: str) -> Path:
    """Resolve a key under `paths:` to an absolute path, creating it if needed."""
    cfg = load_config()
    p = REPO_ROOT / cfg["paths"][key]
    p.mkdir(parents=True, exist_ok=True)
    return p


def source_config(db: str) -> dict[str, Any]:
    """Return the config block for one source database."""
    cfg = load_config()
    try:
        return cfg["sources"][db]
    except KeyError as exc:
        known = ", ".join(cfg["sources"])
        raise KeyError(f"unknown source {db!r}; known sources: {known}") from exc
