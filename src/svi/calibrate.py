"""Section 5.2 calibration recipe applied to a real option panel.

1. Square-root SVI (SSVI with phi = eta / sqrt(theta)) fitted to mid prices of all slices: the initial guess.
2. Raw SVI slice by slice, shortest expiry first, minimising squared price errors plus a large penalty for
   crossing the neighbouring slices (crossedness, Definition 5.1) and for negative density (g < 0).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .arbitrage import grid, min_g
from .black import otm_price
from .formulas import RawSVI, phi_power, raw_g, ssvi_to_raw, ssvi_w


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


def fit_sqrt_ssvi(slices: list[pd.DataFrame], thetas: np.ndarray, start: dict, tol: float) -> dict:
    """Global (rho, eta) of square-root SVI on mid prices, inside Theorem 4.2's no-butterfly region."""
    ks = [s["k"].to_numpy() for s in slices]
    calls = [s["k"].to_numpy() >= 0 for s in slices]
    prices = [s["price"].to_numpy() for s in slices]
    scales = [price_scale(s, "paper") for s in slices]

    def resid(x):
        rho, eta = x
        out = []
        for k, c, px, sc, th in zip(ks, calls, prices, scales, thetas):
            out.append((otm_price(k, ssvi_w(k, th, rho, phi_power(th, eta, 0.5)), c) - px) / sc)
        # Theorem 4.2 with phi = eta / sqrt(theta): eta sqrt(theta) (1+|rho|) < 4 and eta^2 (1+|rho|) <= 4.
        viol = max(0.0, eta * np.sqrt(thetas.max()) * (1 + abs(rho)) - 4) + max(0.0, eta**2 * (1 + abs(rho)) - 4)
        return np.concatenate(out + [[1e3 * viol]])

    res = least_squares(resid, x0=[start["rho"], start["eta"]], bounds=([-0.999, 1e-4], [0.999, 10.0]),
                        x_scale="jac", ftol=tol, xtol=tol, gtol=tol)
    rho, eta = res.x
    return {"rho": float(rho), "eta": float(eta), "cost": float(res.cost)}


def price_scale(sl: pd.DataFrame, weighting: str) -> np.ndarray:
    """Divisor for each quote's price residual.

    'paper': one constant per slice (median half-spread in forward units). The paper's unweighted sum of squared
             price differences has the same minimiser; the constant only brings residuals to order one so the
             optimiser's tolerances and the penalty weights mean the same thing on every slice.
    'spread': each quote's own half-spread, i.e. errors measured in units of the quote's bid-ask half-width.
    """
    half = ((sl["ask"] - sl["bid"]) / 2 / (sl["D"] * sl["F"])).to_numpy()
    return np.full_like(half, np.median(half)) if weighting == "paper" else half


def _unconstrained_iv_start(sl: pd.DataFrame, lo, hi, tol: float) -> np.ndarray:
    """Second starting point: plain least squares on implied vol, no arbitrage terms."""
    k, iv, T = sl["k"].to_numpy(), sl["iv_mid"].to_numpy(), sl["T"].iloc[0]
    r = lambda x: np.sqrt(np.maximum(RawSVI(*x).w(k), 1e-12) / T) - iv
    starts = [[float(np.min(sl["w_mid"])), 0.1, -0.7, m0, s0] for m0 in (-0.2, 0.0, 0.1) for s0 in (0.05, 0.2)]
    fits = [least_squares(r, np.clip(s, lo, hi), bounds=(lo, hi), x_scale="jac", ftol=tol, xtol=tol, gtol=tol)
            for s in starts]
    return min(fits, key=lambda f: f.cost).x


def _penalised_residuals(x, k, is_call, price, scale, k_fly, k_cal, w_prev, lam_fly, lam_cal):
    """Price residuals plus smooth penalties (grid integrals of squared violations).

    Butterfly: max(0, -g)^2 over the whole check range. Calendar: max(0, w_prev - w)^2 over the quoted range
    of this slice and the previous one. Lee's slope bound and non-negative variance as extra terms.
    """
    p = RawSVI(*x)
    out = [(otm_price(k, np.maximum(p.w(k), 1e-12), is_call) - price) / scale,
           np.sqrt(lam_fly * (k_fly[1] - k_fly[0])) * np.maximum(0.0, -raw_g(p, k_fly)),
           np.sqrt(lam_fly) * np.array([max(0.0, p.b * (1 + abs(p.rho)) - 2),
                                         max(0.0, -(p.a + p.b * p.sigma * np.sqrt(1 - p.rho**2)))])]
    if w_prev is not None:
        out.append(np.sqrt(lam_cal * (k_cal[1] - k_cal[0])) * np.maximum(0.0, w_prev - p.w(k_cal)))
    return np.concatenate(out)


def repair_butterfly(p: RawSVI, T: float, k_check: np.ndarray) -> tuple[RawSVI, str]:
    """Section 5.1 / Example 5.1: keep (v, psi, p) and v_tilde, lower the call wing c to the largest value with
    g >= 0. Only needed for tiny violations left by the penalty method, which sit in the extrapolated call wing."""
    from .formulas import jw_to_raw, raw_to_jw
    from .replicate import optimal_by_boundary, with_wing

    if min_g(p, k_check)[0] >= 0:
        return p, "none"

    def lower_call_wing(q: RawSVI) -> RawSVI:
        j = raw_to_jw(q, T)
        return jw_to_raw(with_wing(j, optimal_by_boundary(j, T, k_check), j.v_tilde), T)

    def mirror(q: RawSVI) -> RawSVI:
        # w(k) -> w(-k) maps g(k) to g(-k), so a put-wing violation becomes a call-wing one
        return RawSVI(a=q.a, b=q.b, rho=-q.rho, m=-q.m, sigma=q.sigma)

    for label, fix in (("call_wing", lambda q: lower_call_wing(q)),
                       ("put_wing", lambda q: mirror(lower_call_wing(mirror(q)))),
                       ("both_wings", lambda q: mirror(lower_call_wing(mirror(lower_call_wing(q)))))):
        try:
            cand = fix(p)
        except (RuntimeError, ValueError):
            continue
        if min_g(cand, k_check)[0] >= 0:
            return cand, label
    return p, "unrepaired"


def fit_svi_slices(slices: list[pd.DataFrame], start: list[RawSVI], cal: dict, weighting: str,
                   k_check: np.ndarray) -> tuple[list[RawSVI], list[str]]:
    """Shortest expiry first. For each slice and each starting point (SSVI slice, unconstrained IV fit, previous
    fitted slice) the penalised problem is solved for an increasing sequence of penalty weights, each solve
    starting from the last (penalty continuation). The lowest price error wins; leftover butterfly violations are
    removed with the paper's own call-wing repair."""
    k_fly = grid(cal["constraint_grid"])
    b = cal["bounds"]
    lo = [b["a"][0], b["b"][0], b["rho"][0], b["m"][0], b["sigma"][0]]
    hi = [b["a"][1], b["b"][1], b["rho"][1], b["m"][1], b["sigma"][1]]
    tol = float(cal["tolerance"])
    lams = [float(v) for v in cal["penalty_path"]]
    as_x = lambda p: [p.a, p.b, p.rho, p.m, p.sigma]
    fitted: list[RawSVI] = []
    how: list[str] = []
    for i, sl in enumerate(slices):
        k, is_call, px = sl["k"].to_numpy(), sl["k"].to_numpy() >= 0, sl["price"].to_numpy()
        sc = price_scale(sl, weighting)
        prev = fitted[-1] if fitted else None
        if prev is not None:
            lo_k = min(k.min(), slices[i - 1]["k"].min()) - cal["calendar_margin"]
            hi_k = max(k.max(), slices[i - 1]["k"].max()) + cal["calendar_margin"]
            k_cal = np.linspace(lo_k, hi_k, int(cal["calendar_points"]))
            w_prev = prev.w(k_cal)
        else:
            k_cal, w_prev = None, None
        starts = [as_x(start[i]), _unconstrained_iv_start(sl, lo, hi, tol)] + ([as_x(prev)] if prev else [])
        best, best_err = None, np.inf
        for x in starts:
            x = np.clip(x, lo, hi)
            for lam in lams:
                x = least_squares(_penalised_residuals, x0=x, bounds=(lo, hi), x_scale="jac", ftol=tol, xtol=tol,
                                  gtol=tol, max_nfev=int(cal["max_nfev"]),
                                  args=(k, is_call, px, sc, k_fly, k_cal, w_prev, lam, lam)).x
            err = float(np.sum(((otm_price(k, np.maximum(RawSVI(*x).w(k), 1e-12), is_call) - px) / sc) ** 2))
            if err < best_err:
                best, best_err = RawSVI(*x), err
        best, h = repair_butterfly(best, sl["T"].iloc[0], k_check)
        fitted.append(best)
        how.append(h)
    return fitted, how


def calibrate(panel: pd.DataFrame, cfg: dict, holdout_mask: np.ndarray | None = None,
              weighting: str | None = None) -> dict:
    """Full recipe on the panel (optionally fitting only rows where holdout_mask is False)."""
    cal = cfg["calibration"]
    weighting = weighting or cal["weighting"]
    use = panel if holdout_mask is None else panel[~holdout_mask]
    slices = [g.sort_values("k") for _, g in use.groupby("T", sort=True)]
    T = np.array([s["T"].iloc[0] for s in slices])
    theta_raw = np.array([atm_total_variance(s) for s in slices])
    thetas = isotonic_increasing(theta_raw)
    ssvi = fit_sqrt_ssvi(slices, thetas, cal["sqrt_svi_start"], float(cal["tolerance"]))
    start = [ssvi_to_raw(th, ssvi["rho"], float(phi_power(th, ssvi["eta"], 0.5))) for th in thetas]
    svi, repairs = fit_svi_slices(slices, start, cal, weighting, grid(cfg["replication"]["check_grid"]))
    b = cal["bounds"]
    lo = [b["a"][0], b["b"][0], b["rho"][0], b["m"][0], b["sigma"][0]]
    hi = [b["a"][1], b["b"][1], b["rho"][1], b["m"][1], b["sigma"][1]]
    free = [RawSVI(*_unconstrained_iv_start(s, lo, hi, float(cal["tolerance"]))) for s in slices]
    return {"T": T, "theta_raw": theta_raw, "theta": thetas, "ssvi": ssvi, "ssvi_slices": start, "svi_slices": svi,
            "repairs": repairs, "free_slices": free}
