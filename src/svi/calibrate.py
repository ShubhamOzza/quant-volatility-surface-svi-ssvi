"""Section 5.2 calibration recipe applied to a real option panel.

1. Square-root SVI (SSVI with phi = eta / sqrt(theta)) fitted to mid prices of all slices: the initial guess.
2. Raw SVI slice by slice, shortest expiry first, minimising squared price errors plus a large penalty for
   crossing the neighbouring slices (crossedness, Definition 5.1) and for negative density (g < 0).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .arbitrage import crossedness, grid, min_g
from .black import otm_price
from .formulas import RawSVI, phi_power, ssvi_to_raw, ssvi_w


def isotonic_increasing(y: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    """Pool-adjacent-violators: the closest non-decreasing sequence (ATM total variance must rise with T)."""
    y = np.asarray(y, float)
    w = np.ones_like(y) if weights is None else np.asarray(weights, float)
    blocks = [[v, wt, 1] for v, wt in zip(y, w)]
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][0] > blocks[i + 1][0]:
            v1, w1, n1 = blocks[i]
            v2, w2, n2 = blocks[i + 1]
            blocks[i] = [(v1 * w1 + v2 * w2) / (w1 + w2), w1 + w2, n1 + n2]
            del blocks[i + 1]
            i = max(i - 1, 0)
        else:
            i += 1
    return np.concatenate([[v] * n for v, _, n in blocks])


def atm_total_variance(sl: pd.DataFrame) -> float:
    """Mid total variance at k = 0, linear between the nearest quotes on each side of the money."""
    k, w = sl["k"].to_numpy(), sl["w_mid"].to_numpy()
    return float(np.interp(0.0, k, w))


def fit_sqrt_ssvi(slices: list[pd.DataFrame], thetas: np.ndarray, start: dict) -> dict:
    """Global (rho, eta) of square-root SVI on mid prices, inside Theorem 4.2's no-butterfly region."""
    ks = [s["k"].to_numpy() for s in slices]
    calls = [s["k"].to_numpy() >= 0 for s in slices]
    prices = [s["price"].to_numpy() for s in slices]

    def resid(x):
        rho, eta = x
        out = []
        for k, c, px, th in zip(ks, calls, prices, thetas):
            out.append(otm_price(k, ssvi_w(k, th, rho, phi_power(th, eta, 0.5)), c) - px)
        # Theorem 4.2 with phi = eta / sqrt(theta): eta sqrt(theta) (1+|rho|) < 4 and eta^2 (1+|rho|) <= 4.
        viol = max(0.0, eta * np.sqrt(thetas.max()) * (1 + abs(rho)) - 4) + max(0.0, eta**2 * (1 + abs(rho)) - 4)
        return np.concatenate(out + [[1e3 * viol]])

    res = least_squares(resid, x0=[start["rho"], start["eta"]], bounds=([-0.999, 1e-4], [0.999, 10.0]))
    rho, eta = res.x
    return {"rho": float(rho), "eta": float(eta), "cost": float(res.cost)}


def _slice_residuals(x, k, is_call, price, k_grid, prev: RawSVI | None, nxt: RawSVI | None, cal: dict):
    p = RawSVI(*x)
    r = [otm_price(k, np.maximum(p.w(k), 1e-12), is_call) - price]
    pen = []
    if prev is not None:
        pen.append(cal["crossedness_penalty"] * crossedness(prev, p, k_grid))
    if nxt is not None:
        pen.append(cal["crossedness_penalty"] * crossedness(p, nxt, k_grid))
    pen.append(cal["butterfly_penalty"] * max(0.0, -min_g(p, k_grid)[0]))
    # keep total variance non-negative: a + b sigma sqrt(1 - rho^2) >= 0
    pen.append(cal["butterfly_penalty"] * max(0.0, -(p.a + p.b * p.sigma * np.sqrt(1 - p.rho**2))))
    return np.concatenate(r + [pen])


def fit_svi_slices(slices: list[pd.DataFrame], start: list[RawSVI], cal: dict) -> list[RawSVI]:
    k_grid = grid(cal["grid"])
    b = cal["bounds"]
    lo = [b["a"][0], b["b"][0], b["rho"][0], b["m"][0], b["sigma"][0]]
    hi = [b["a"][1], b["b"][1], b["rho"][1], b["m"][1], b["sigma"][1]]
    fitted: list[RawSVI] = []
    for i, sl in enumerate(slices):
        x0 = np.clip([start[i].a, start[i].b, start[i].rho, start[i].m, start[i].sigma], lo, hi)
        prev = fitted[i - 1] if i > 0 else None
        nxt = start[i + 1] if i + 1 < len(slices) else None
        res = least_squares(_slice_residuals, x0=x0, bounds=(lo, hi), max_nfev=int(cal["max_nfev"]),
                            args=(sl["k"].to_numpy(), sl["k"].to_numpy() >= 0, sl["price"].to_numpy(), k_grid,
                                  prev, nxt, cal))
        fitted.append(RawSVI(*res.x))
    return fitted


def calibrate(panel: pd.DataFrame, cfg: dict, holdout_mask: np.ndarray | None = None) -> dict:
    """Full recipe on the panel (optionally fitting only rows where holdout_mask is False)."""
    cal = cfg["calibration"]
    use = panel if holdout_mask is None else panel[~holdout_mask]
    slices = [g.sort_values("k") for _, g in use.groupby("T", sort=True)]
    T = np.array([s["T"].iloc[0] for s in slices])
    theta_raw = np.array([atm_total_variance(s) for s in slices])
    thetas = isotonic_increasing(theta_raw)
    ssvi = fit_sqrt_ssvi(slices, thetas, cal["sqrt_svi_start"])
    start = [ssvi_to_raw(th, ssvi["rho"], float(phi_power(th, ssvi["eta"], 0.5))) for th in thetas]
    svi = fit_svi_slices(slices, start, cal)
    return {"T": T, "theta_raw": theta_raw, "theta": thetas, "ssvi": ssvi, "ssvi_slices": start, "svi_slices": svi}
