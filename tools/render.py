"""Render README.md and docs/index.html from templates, filling every number from the project's data files.

No result is typed into a document by hand. A template refers to values by path:

    {{results.example51.jw.v:.6f}}       one value, Python format spec after the colon
    {{targets.example51.jw.v}}           a number transcribed from the paper
    {{config.data.ticker}}               a setting
    {{table:replication}}                results["tables"]["replication"] as a Markdown table
    {{htmltable:replication}}            the same table as HTML
    {{results.claims.c1?holds|fails}}    a yes/no value written as words

Usage (from the project root):
    python tools/render.py            write README.md and docs/index.html
    python tools/render.py --check    exit 1 if either file is out of date (used by the tests)
"""
from __future__ import annotations

import argparse
import html
import json
import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
PAIRS = [("README.template.md", "README.md"), ("docs/index.template.html", "docs/index.html")]
TOKEN = re.compile(r"\{\{\s*([^{}]+?)\s*\}\}")


def load_context(root: Path = ROOT) -> dict:
    ctx = {}
    for key, rel in (("results", "reports/results.json"), ("targets", "paper/targets.json")):
        p = root / rel
        ctx[key] = json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}
    cfg = root / "config.yaml"
    ctx["config"] = yaml.load(cfg.read_text(encoding="utf-8"), Loader=_Loader) if cfg.exists() else {}
    return ctx


class _Loader(yaml.SafeLoader):
    """SafeLoader that also reads 1e6 / 1.0e-4 as floats (plain YAML 1.1 needs an explicit exponent sign)."""


_Loader.add_implicit_resolver(
    "tag:yaml.org,2002:float",
    re.compile(r"^[-+]?(?:\d+\.\d*|\.\d+)(?:[eE][-+]?\d+)?$|^[-+]?\d+[eE][-+]?\d+$"
               r"|^[-+]?\.(?:inf|Inf|INF)$|^\.(?:nan|NaN|NAN)$"),
    list("-+0123456789."))


def lookup(ctx: dict, path: str):
    node = ctx
    for part in path.split("."):
        if isinstance(node, list):
            node = node[int(part)]
        elif isinstance(node, dict) and part in node:
            node = node[part]
        else:
            raise KeyError(f"template refers to missing value: {path}")
    return node


def _fmt(value, spec: str | None) -> str:
    if spec:
        return format(value, spec)
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def _table_rows(ctx: dict, name: str):
    table = lookup(ctx, f"results.tables.{name}")
    cols = table["columns"]
    return cols, [[str(row.get(c, "")) for c in cols] for row in table["rows"]]


def markdown_table(ctx: dict, name: str) -> str:
    cols, rows = _table_rows(ctx, name)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)


def html_table(ctx: dict, name: str) -> str:
    cols, rows = _table_rows(ctx, name)
    head = "".join(f"<th>{html.escape(c)}</th>" for c in cols)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(v)}</td>" for v in r) + "</tr>" for r in rows)
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def render_text(text: str, ctx: dict) -> str:
    def repl(m: re.Match) -> str:
        expr = m.group(1)
        if expr.startswith("table:"):
            return markdown_table(ctx, expr[6:])
        if expr.startswith("htmltable:"):
            return html_table(ctx, expr[10:])
        if "?" in expr:
            path, _, words = expr.partition("?")
            yes, _, no = words.partition("|")
            return yes if lookup(ctx, path.strip()) else no
        path, _, spec = expr.partition(":")
        return _fmt(lookup(ctx, path.strip()), spec.strip() or None)

    return TOKEN.sub(repl, text)


def render_all(root: Path = ROOT, check: bool = False) -> list[str]:
    ctx = load_context(root)
    stale = []
    for src, dst in PAIRS:
        s, d = root / src, root / dst
        if not s.exists():
            continue
        out = render_text(s.read_text(encoding="utf-8"), ctx)
        current = d.read_text(encoding="utf-8") if d.exists() else None
        if out != current:
            stale.append(dst)
            if not check:
                d.parent.mkdir(parents=True, exist_ok=True)
                d.write_text(out, encoding="utf-8", newline="\n")
    return stale


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    stale = render_all(check=args.check)
    if args.check and stale:
        print("out of date:", ", ".join(stale))
        sys.exit(1)
    print("rendered" if not args.check else "up to date", ", ".join(stale) if stale else "")
