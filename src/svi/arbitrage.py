"""Static-arbitrage checks: butterfly (Lemma 2.2) and calendar spread crossedness (Definition 5.1)."""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from .formulas import RawSVI, raw_g


def grid(spec: dict) -> np.ndarray:
    return np.linspace(spec["min"], spec["max"], int(spec["n"]))


def min_g(p: RawSVI, k: np.ndarray) -> tuple[float, float]:
    """Smallest g(k) on the grid and where it occurs. Negative means butterfly arbitrage."""
    g = raw_g(p, k)
    i = int(np.argmin(g))
    return float(g[i]), float(k[i])


def right_wing_ok(p: RawSVI) -> bool:
    """Second half of Lemma 2.2: d_+(k) -> -inf, which for SVI means the right-wing slope b(1 + rho) < 2 (Lee)."""
    return p.b * (1 + p.rho) < 2


def slice_crossings(p1: RawSVI, p2: RawSVI, k: np.ndarray) -> np.ndarray:
    """Real roots of w(k; chi1) = w(k; chi2), found by bracketing sign changes on the grid and refining with Brent.

    The paper solves the same equation through a quartic (3.7); bracketing on a wide, fine grid finds the same
    genuine roots without the spurious ones created by squaring (Remark 3.1).
    """
    d = p2.w(k) - p1.w(k)
    roots = []
    for i in np.nonzero(np.sign(d[:-1]) * np.sign(d[1:]) < 0)[0]:
        roots.append(brentq(lambda x: float(p2.w(x) - p1.w(x)), k[i], k[i + 1]))
    roots += list(k[d == 0])
    return np.sort(np.asarray(roots, dtype=float))


def crossedness(p1: RawSVI, p2: RawSVI, k: np.ndarray) -> float:
    """Definition 5.1 for slices t1 < t2: the largest amount by which slice 1 sits above slice 2 between crossings.

    With no crossing the paper sets crossedness to zero. That would miss a shorter slice lying entirely above
    the longer one, so in that case the gap at the money is returned instead (zero when correctly ordered).
    """
    roots = slice_crossings(p1, p2, k)
    if roots.size == 0:
        return float(max(0.0, p1.w(0.0) - p2.w(0.0)))
    pts = [roots[0] - 1] + [(roots[i - 1] + roots[i]) / 2 for i in range(1, roots.size)] + [roots[-1] + 1]
    return float(max(max(0.0, p1.w(x) - p2.w(x)) for x in pts))


def calendar_violations(slices: list[RawSVI], k: np.ndarray) -> list[float]:
    """Crossedness of each consecutive pair of slices (sorted by expiry)."""
    return [crossedness(slices[i], slices[i + 1], k) for i in range(len(slices) - 1)]
