"""Layouts: a dataset or snapshot file layout is a TOML file, not code."""

from __future__ import annotations

import tomllib
from importlib import resources
from pathlib import Path


class LayoutError(ValueError):
    pass


def load_layout(name_or_path: str) -> dict:
    p = Path(name_or_path)
    if p.suffix == ".toml" and p.exists():
        return tomllib.loads(p.read_text(encoding="utf-8"))
    try:
        text = resources.files("boundcheck").joinpath("layouts", f"{name_or_path}.toml").read_text(encoding="utf-8")
    except (FileNotFoundError, ModuleNotFoundError):
        raise LayoutError(f"no layout file {name_or_path!r} and no packaged layout of that name "
                          f"(packaged: {', '.join(list_layouts())})") from None
    return tomllib.loads(text)


def list_layouts() -> list[str]:
    d = resources.files("boundcheck").joinpath("layouts")
    return sorted(p.name[:-5] for p in d.iterdir() if p.name.endswith(".toml"))


def check_dataset_layout(cfg: dict) -> dict:
    inp, fld, val = cfg.get("input"), cfg.get("fields"), cfg.get("value")
    if not isinstance(inp, dict) or inp.get("format") not in ("table", "records", "mapping"):
        raise LayoutError("[input] format must be one of: table, records, mapping")
    if not isinstance(fld, dict):
        raise LayoutError("a [fields] table is required")
    if "sequence" not in fld and "sequence_from_id" not in fld:
        raise LayoutError("[fields] needs `sequence` or `sequence_from_id`")
    if "species" not in fld and "fixed_species" not in fld:
        raise LayoutError("[fields] needs `species` or `fixed_species`")
    if not isinstance(val, dict) or "field" not in val:
        raise LayoutError("[value] needs `field`")
    if val.get("scale", "linear") not in ("linear", "log10", "pmic"):
        raise LayoutError("[value] scale must be linear, log10 or pmic")
    if ("unit" in val) == ("unit_field" in val):
        raise LayoutError("[value] needs exactly one of `unit` (fixed) and `unit_field` (per record)")
    if inp["format"] == "mapping" and "items" not in fld:
        raise LayoutError("a mapping layout needs [fields] items = <path to the per-organism dict>")
    return cfg


def check_snapshot_layout(cfg: dict) -> dict:
    s = cfg.get("snapshot")
    need = ("sequence", "activities", "species", "concentration", "unit")
    if not isinstance(s, dict) or any(k not in s for k in need):
        raise LayoutError(f"[snapshot] needs {', '.join(need)}")
    return cfg
