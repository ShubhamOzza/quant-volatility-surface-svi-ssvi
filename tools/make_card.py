"""Write reports/card.json, the portfolio card, from results.json.

The text comes from tokens and the thumbnail is drawn from g(k) of the Vogt smile and of its repair at the
arbitrage boundary around the region where the first is negative, computed from the paper's parameters, so the card carries no typed number.

    python tools/make_card.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "src"))
from render import load_context, render_text  # noqa: E402
from svi.formulas import jw_to_raw, raw_g, raw_to_jw  # noqa: E402
from svi.replicate import vogt_smile, with_wing  # noqa: E402

TITLE = "Can SVI Fit a Real Option Smile Without Allowing Arbitrage? Replicating Gatheral & Jacquier (2014)"
DESC = ("Rebuilt Gatheral and Jacquier's arbitrage-free SVI from the formulas up: {{results.n_exact_match}} of "
        "{{results.n_exact}} closed-form numbers reproduce to every printed digit, the 'optimal' repaired wing does not "
        "({{results.optimal_c_rel_gap:.1%}} off), and Remark 4.4 fails for gamma above 1/2. On a real SPX chain "
        "({{results.real.n_expiries}} expiries, {{results.real.n_quotes:,}} quotes) the recipe removes, or shrinks to "
        "near zero, the arbitrage that all {{results.real.n_free_with_arbitrage}} unconstrained fits contain, but the paper's 'almost "
        "perfect' fit fails a pre-registered test in {{results.real.claim.n_rest_failing}} of "
        "{{results.real.claim.n_rest}} expiries.")


def thumb(ctx: dict) -> str:
    targets, res = ctx["targets"], ctx["results"]
    p, t = vogt_smile(targets)
    j = raw_to_jw(p, t)
    fixed = jw_to_raw(with_wing(j, res["replication"]["optimal_boundary"]["c"], j.v_tilde), t)
    # zoom on the region where the Vogt smile's g is negative, twice its width, so the dip below zero shows
    a, b = res["replication"]["vogt"]["negative_region"]
    k = np.linspace((a + b) / 2 - (b - a), (a + b) / 2 + (b - a), 121)
    curves = [(raw_g(p, k), "#B5432F"), (raw_g(fixed, k), "#1F5C3E")]
    lo = min(0.0, *(float(c.min()) for c, _ in curves))
    hi = max(float(c.max()) for c, _ in curves)
    x = lambda v: 14 + (v - k[0]) / (k[-1] - k[0]) * 292  # noqa: E731
    y = lambda v: 146 - (v - lo) / (hi - lo) * 116  # noqa: E731
    out = ['<svg viewBox="0 0 320 160" preserveAspectRatio="none">',
           '<text x="160" y="16" font-family="IBM Plex Mono,monospace" font-size="8.5" fill="rgba(20,30,20,.45)" '
           'text-anchor="middle">BUTTERFLY TEST g(k): VOGT SMILE vs REPAIRED WING</text>',
           f'<line x1="14" y1="{y(0):.1f}" x2="306" y2="{y(0):.1f}" stroke="#9aa5b1" stroke-width="0.8"/>']
    for vals, col in curves:
        pts = " ".join(f"{x(a):.1f},{y(b):.1f}" for a, b in zip(k, vals))
        out.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="1.8"/>')
    out.append("</svg>")
    return "".join(out)


if __name__ == "__main__":
    ctx = load_context(ROOT)
    card = {"tag": "Replication", "title": TITLE, "desc": render_text(DESC, ctx),
            "stack": ["Python", "SciPy", "SVI / SSVI", "SPX options"],
            "page": "projects/arbitrage-free-svi-gatheral-jacquier-2014.html",
            "thumb": thumb(ctx)}
    out = ROOT / "reports" / "card.json"
    out.write_text(json.dumps(card, indent=1, ensure_ascii=False), encoding="utf-8")
    print(out.relative_to(ROOT))
