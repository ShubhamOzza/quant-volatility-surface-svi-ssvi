"""Undiscounted Black (1976) prices in forward units (F = 1) and implied total variance by root finding."""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm


def otm_price(k, w, is_call):
    """Undiscounted price / F of a call (is_call) or put at log-strike k with total variance w."""
    k, w, is_call = np.broadcast_arrays(np.asarray(k, float), np.asarray(w, float), np.asarray(is_call, bool))
    sw = np.sqrt(np.maximum(w, 1e-300))
    d1 = -k / sw + sw / 2
    d2 = d1 - sw
    call = norm.cdf(d1) - np.exp(k) * norm.cdf(d2)
    put = np.exp(k) * norm.cdf(-d2) - norm.cdf(-d1)
    return np.where(is_call, call, put)


def intrinsic(k, is_call):
    k = np.asarray(k, float)
    return np.where(is_call, np.maximum(1 - np.exp(k), 0), np.maximum(np.exp(k) - 1, 0))


def implied_total_variance(price, k, is_call, w_bounds=(1e-10, 25.0)) -> float:
    """Total variance w that reproduces an undiscounted price / F. NaN when the price is outside no-arbitrage bounds."""
    lo_price = float(intrinsic(k, is_call))
    hi_price = 1.0 if is_call else float(np.exp(k))
    if not (lo_price < price < hi_price):
        return np.nan
    f = lambda w: float(otm_price(k, w, is_call)) - price
    lo, hi = w_bounds
    if f(lo) > 0 or f(hi) < 0:
        return np.nan
    return brentq(f, lo, hi, xtol=1e-14, rtol=1e-12, maxiter=200)


def implied_vol(price, k, t, is_call, vol_bounds) -> float:
    w = implied_total_variance(price, k, is_call, (vol_bounds[0] ** 2 * t, vol_bounds[1] ** 2 * t))
    return np.sqrt(w / t) if np.isfinite(w) else np.nan
