"""Paths, settings and paper targets. Everything else imports from here."""
from __future__ import annotations

import json
import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]


class _Loader(yaml.SafeLoader):
    """SafeLoader that also reads 1e6 / 1.0e-4 as floats (plain YAML 1.1 needs an explicit exponent sign)."""


_Loader.add_implicit_resolver(
    "tag:yaml.org,2002:float",
    re.compile(r"^[-+]?(?:\d+\.\d*|\.\d+)(?:[eE][-+]?\d+)?$|^[-+]?\d+[eE][-+]?\d+$"
               r"|^[-+]?\.(?:inf|Inf|INF)$|^\.(?:nan|NaN|NAN)$"),
    list("-+0123456789."))


def read_yaml(text: str) -> dict:
    return yaml.load(text, Loader=_Loader)


def load_config() -> dict:
    return read_yaml((ROOT / "config.yaml").read_text(encoding="utf-8"))


def load_targets() -> dict:
    return json.loads((ROOT / "paper" / "targets.json").read_text(encoding="utf-8"))


def path(rel: str) -> Path:
    p = ROOT / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    return p
