"""Fit quality, arbitrage checks, the Section 5.4 claim, an overfitting check and the skew-scaling extension."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .arbitrage import crossedness, grid, min_g, right_wing_ok
from .calibrate import calibrate
from .formulas import RawSVI, raw_to_jw


def slice_metrics(sl: pd.DataFrame, p: RawSVI) -> dict:
    T = sl["T"].iloc[0]
    iv_fit = np.sqrt(np.maximum(p.w(sl["k"].to_numpy()), 0) / T)
    err = iv_fit - sl["iv_mid"].to_numpy()
    lo = np.nan_to_num(sl["iv_bid"].to_numpy(), nan=0.0)
    inside = (iv_fit >= lo) & (iv_fit <= sl["iv_ask"].to_numpy())
    return {"rmse_vol_pts": float(100 * np.sqrt(np.mean(err**2))),
            "median_abs_err_vol_pts": float(100 * np.median(np.abs(err))),
            "median_half_spread_vol_pts": float(100 * np.median((sl["iv_ask"] - lo) / 2)),
            "within_spread_share": float(np.mean(inside))}


def quoted_calendar_gap(sl1: pd.DataFrame, sl2: pd.DataFrame, p1: RawSVI, p2: RawSVI, n: int = 401) -> float:
    """Largest amount by which the shorter slice sits above the longer one inside their quoted log-strikes."""
    k = np.linspace(min(sl1["k"].min(), sl2["k"].min()), max(sl1["k"].max(), sl2["k"].max()), n)
    return float(max(0.0, np.max(p1.w(k) - p2.w(k))))


def evaluate(panel: pd.DataFrame, expiries: pd.DataFrame, fit: dict, cfg: dict) -> pd.DataFrame:
    k_check = grid(cfg["replication"]["check_grid"])
    slices = [g.sort_values("k") for _, g in panel.groupby("T", sort=True)]
    rows = []
    for i, (sl, p, s0, pf) in enumerate(zip(slices, fit["svi_slices"], fit["ssvi_slices"], fit["free_slices"])):
        m_svi, m_ssvi, m_free = slice_metrics(sl, p), slice_metrics(sl, s0), slice_metrics(sl, pf)
        j = raw_to_jw(p, sl["T"].iloc[0])
        rows.append({"expiry": expiries.loc[i, "expiry"], "T": float(sl["T"].iloc[0]), "n_quotes": int(len(sl)),
                     "atm_vol": float(np.sqrt(fit["theta"][i] / sl["T"].iloc[0])),
                     "svi_rmse": m_svi["rmse_vol_pts"], "svi_within_spread": m_svi["within_spread_share"],
                     "svi_median_abs_err": m_svi["median_abs_err_vol_pts"],
                     "half_spread": m_svi["median_half_spread_vol_pts"],
                     "ssvi_rmse": m_ssvi["rmse_vol_pts"], "ssvi_within_spread": m_ssvi["within_spread_share"],
                     "free_rmse": m_free["rmse_vol_pts"], "free_within_spread": m_free["within_spread_share"],
                     "free_min_g": min_g(pf, k_check)[0],
                     "min_g": min_g(p, k_check)[0], "right_wing_ok": right_wing_ok(p),
                     "crossedness_next": (crossedness(p, fit["svi_slices"][i + 1], k_check)
                                          if i + 1 < len(slices) else 0.0),
                     "calendar_gap_quoted": (quoted_calendar_gap(sl, slices[i + 1], p, fit["svi_slices"][i + 1])
                                             if i + 1 < len(slices) else 0.0),
                     "repair": fit["repairs"][i],
                     "jw_psi": j.psi, "jw_p": j.p, "jw_c": j.c,
                     # psi_t = w'(0) / (2 sqrt(w)) is the vol skew scaled by sqrt(t): d sigma / dk at k = 0 = psi_t / sqrt(t)
                     "atm_vol_skew": j.psi / np.sqrt(sl["T"].iloc[0])})
    return pd.DataFrame(rows)


def claim_test(per_slice: pd.DataFrame, cfg: dict) -> dict:
    """Section 5.4: almost perfect fit for every expiry except the first (threshold fixed in config)."""
    thr = cfg["claims"]["within_spread_share_min"]
    rest = per_slice.iloc[1:]
    failing = rest[rest["svi_within_spread"] < thr]
    return {"threshold": thr, "first_expiry_within_spread": float(per_slice["svi_within_spread"].iloc[0]),
            "rest_min_within_spread": float(rest["svi_within_spread"].min()),
            "rest_median_within_spread": float(rest["svi_within_spread"].median()),
            "n_rest": int(len(rest)), "n_rest_failing": int(len(failing)),
            "failing_expiries": failing["expiry"].tolist(), "holds": bool(len(failing) == 0),
            "first_is_worst": bool(per_slice["svi_within_spread"].iloc[0] == per_slice["svi_within_spread"].min())}


def holdout_check(panel: pd.DataFrame, cfg: dict) -> dict:
    """Refit without every n-th strike of each expiry; compare errors on held-out vs fitted quotes."""
    every = int(cfg["calibration"]["holdout_every"])
    rank = panel.groupby("T").cumcount()
    mask = (rank % every == every // 2).to_numpy()
    fit = calibrate(panel, cfg, holdout_mask=mask)
    out = {}
    for name, key in (("svi", "svi_slices"), ("ssvi", "ssvi_slices")):
        ins, outs = [], []
        for (T, g), p in zip(panel.groupby("T", sort=True), fit[key]):
            m = mask[g.index]
            iv = np.sqrt(np.maximum(p.w(g["k"].to_numpy()), 0) / T)
            e = 100 * (iv - g["iv_mid"].to_numpy())
            ins.append(e[~m]), outs.append(e[m])
        ins, outs = np.concatenate(ins), np.concatenate(outs)
        out[name] = {"in_sample_rmse": float(np.sqrt(np.mean(ins**2))), "holdout_rmse": float(np.sqrt(np.mean(outs**2))),
                     "n_holdout": int(outs.size)}
    out["every"] = every
    return out


def skew_scaling(per_slice: pd.DataFrame, cfg: dict) -> dict:
    """Extension: slope of log|d sigma / dk at k = 0| on log T. Square-root SVI implies exactly -1/2
    (its ATM vol skew is rho eta / (2 sqrt(T))).

    Bootstrap over expiries (resampling whole slices) gives the confidence interval.
    """
    e = cfg["extension"]
    d = per_slice[(per_slice["T"] >= e["skew_min_years"]) & (per_slice["atm_vol_skew"] < 0)]
    x, y = np.log(d["T"].to_numpy()), np.log(-d["atm_vol_skew"].to_numpy())
    slope = float(np.polyfit(x, y, 1)[0])
    rng = np.random.default_rng(e["bootstrap"]["seed"])
    boots = []
    for _ in range(int(e["bootstrap"]["n"])):
        idx = rng.integers(0, len(x), len(x))
        if np.ptp(x[idx]) > 0:
            boots.append(np.polyfit(x[idx], y[idx], 1)[0])
    a = (1 - e["ci_level"]) / 2
    lo, hi = np.quantile(boots, [a, 1 - a])
    return {"slope": slope, "ci_low": float(lo), "ci_high": float(hi), "n_expiries": int(len(d)),
            "sqrt_svi_slope": -0.5, "sqrt_svi_inside_ci": bool(lo <= -0.5 <= hi)}
