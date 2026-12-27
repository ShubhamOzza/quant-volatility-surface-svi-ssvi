"""Real SPX option quotes: download once, store a dated snapshot, and turn it into an implied-volatility panel.

The paper used SPX quotes at 3pm on 15-Sep-2011 supplied by Baruch College; those are not public. This module
takes the same kind of data, a full SPX chain with bids and asks, from Yahoo Finance and saves it so every
number in the report can be recomputed from the file in `data/`.
"""
from __future__ import annotations

import json
import re
from datetime import datetime, timezone
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd

from .black import implied_total_variance
from .config import path

COLUMNS = ["expiry", "type", "contractSymbol", "strike", "bid", "ask", "lastPrice", "lastTradeDate", "volume",
           "openInterest"]


def download_snapshot(cfg: dict) -> pd.DataFrame:
    """Fetch every listed expiry of the underlying's chain and write the snapshot CSV + metadata JSON."""
    import yfinance as yf

    d = cfg["data"]
    tk = yf.Ticker(d["underlying"])
    frames = []
    for exp in tk.options:
        chain = tk.option_chain(exp)
        for kind, df in (("call", chain.calls), ("put", chain.puts)):
            df = df.copy()
            df["expiry"], df["type"] = exp, kind
            frames.append(df[COLUMNS])
    snap = pd.concat(frames, ignore_index=True)
    snap["lastTradeDate"] = pd.to_datetime(snap["lastTradeDate"], utc=True)
    hist = tk.history(period="10d")
    meta = {"source": "Yahoo Finance via yfinance", "underlying": d["underlying"],
            "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "last_trade_utc": snap["lastTradeDate"].max().isoformat(),
            "spot_close": float(hist["Close"].iloc[-1]), "spot_date": str(hist.index[-1].date()),
            "n_rows": int(len(snap)), "n_expiries": int(snap["expiry"].nunique())}
    snap.to_csv(path(d["snapshot_csv"]), index=False)
    path(d["snapshot_meta"]).write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return snap


def load_snapshot(cfg: dict) -> tuple[pd.DataFrame, dict]:
    d = cfg["data"]
    snap = pd.read_csv(path(d["snapshot_csv"]), parse_dates=["lastTradeDate"])
    snap["lastTradeDate"] = pd.to_datetime(snap["lastTradeDate"], utc=True)
    meta = json.loads(path(d["snapshot_meta"]).read_text(encoding="utf-8"))
    return snap, meta


def root_of(symbol: str) -> str:
    return re.match(r"[A-Z]+", symbol).group(0)


def choose_root(snap: pd.DataFrame, preferred: str) -> pd.DataFrame:
    """One settlement style per expiry: the preferred root (PM-settled SPXW) when listed, otherwise the other."""
    snap = snap.assign(root=snap["contractSymbol"].map(root_of))
    keep = []
    for _, g in snap.groupby("expiry"):
        roots = set(g["root"])
        keep.append(g[g["root"] == (preferred if preferred in roots else sorted(roots)[0])])
    return pd.concat(keep, ignore_index=True)


def years_to_expiry(expiry: str, root: str, valuation: pd.Timestamp, cfg: dict) -> float:
    d = cfg["data"]
    hh, mm = map(int, d["settle_time"][root].split(":"))
    tz = ZoneInfo(d["timezone"])
    settle = datetime.fromisoformat(expiry).replace(hour=hh, minute=mm, tzinfo=tz)
    return (settle - valuation.to_pydatetime()).total_seconds() / (86400 * d["day_count"])


def parity_forward(g: pd.DataFrame, n: int) -> tuple[float, float]:
    """Forward F and discount factor D from C - P = D F - D K on the n strikes nearest the money (OLS)."""
    c = g[g["type"] == "call"].set_index("strike")["mid"]
    p = g[g["type"] == "put"].set_index("strike")["mid"]
    both = pd.concat([c, p], axis=1, keys=["c", "p"]).dropna()
    if len(both) < 3:
        return np.nan, np.nan
    diff = both["c"] - both["p"]
    k0 = diff.abs().idxmin()
    near = both.loc[(both.index.to_series() - k0).abs().sort_values().index[:n]]
    y = (near["c"] - near["p"]).to_numpy()
    X = np.column_stack([np.ones(len(near)), near.index.to_numpy(dtype=float)])
    intercept, slope = np.linalg.lstsq(X, y, rcond=None)[0]
    D = -slope
    return intercept / D, D


def rate_curve(points: pd.DataFrame) -> tuple[float, float]:
    """Robust (Huber) straight line r(T) = r0 + r1 T through the parity-implied rates of all expiries.

    Single-expiry parity slopes are noisy at short maturities (a 5-cent quote error over a few strikes moves the
    implied rate by tens of percent), so each expiry borrows strength from the others.
    """
    import statsmodels.api as sm

    X = sm.add_constant(points["T"].to_numpy())
    fit = sm.RLM(points["r"].to_numpy(), X, M=sm.robust.norms.HuberT()).fit()
    return float(fit.params[0]), float(fit.params[1])


def forward_given_discount(g: pd.DataFrame, D: float, n: int) -> float:
    """Median of K + (C - P) / D over the n strikes nearest the money."""
    c = g[g["type"] == "call"].set_index("strike")["mid"]
    p = g[g["type"] == "put"].set_index("strike")["mid"]
    both = pd.concat([c, p], axis=1, keys=["c", "p"]).dropna()
    k0 = (both["c"] - both["p"]).abs().idxmin()
    near = both.loc[(both.index.to_series() - k0).abs().sort_values().index[:n]]
    return float(np.median(near.index.to_numpy(dtype=float) + (near["c"] - near["p"]).to_numpy() / D))


def stale_quote_mask(otm: pd.DataFrame, tol_mult: float) -> np.ndarray:
    """Model-free filter: flag quotes that break monotonicity or convexity of call prices in strike.

    Puts are turned into call prices by put-call parity in forward units (c = p + 1 - K/F). A quote is a
    violator when its mid sits more than tol_mult half-spreads above the chord of its neighbours or outside the
    monotone band. The worst violator is removed and the check repeated, so one stale quote does not take its
    neighbours with it. Returns True for quotes to drop.
    """
    o = otm.sort_values("k")
    x = np.exp(o["k"].to_numpy())
    half = ((o["ask"] - o["bid"]) / 2 / (o["D"] * o["F"])).to_numpy() * tol_mult
    c = o["price"].to_numpy() + np.where(o["type"].to_numpy() == "put", 1 - x, 0.0)
    keep = np.ones(len(o), bool)
    while keep.sum() >= 3:
        idx = np.nonzero(keep)[0]
        xi, ci, hi = x[idx], c[idx], half[idx]
        chord = ci[:-2] + (ci[2:] - ci[:-2]) * (xi[1:-1] - xi[:-2]) / (xi[2:] - xi[:-2])
        convex_v = ci[1:-1] - chord - hi[1:-1]
        mono_v = np.maximum(ci[1:-1] - ci[:-2] - hi[1:-1], ci[2:] - ci[1:-1] - hi[1:-1])
        v = np.maximum(convex_v, mono_v)
        if v.max() <= 0:
            break
        keep[idx[1 + int(np.argmax(v))]] = False
    out = np.zeros(len(otm), bool)
    out[otm.index.get_indexer(o.index[~keep])] = True
    return out


def build_panel(snap: pd.DataFrame, meta: dict, cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Out-of-the-money quotes with bid / mid / ask implied vols, one row per expiry (T, F, D), and the rate curve."""
    f = cfg["filters"]
    valuation = pd.Timestamp(meta["last_trade_utc"])
    snap = choose_root(snap, cfg["data"]["preferred_root"])
    snap = snap[(snap["bid"] >= f["min_bid"]) & (snap["ask"] > snap["bid"])].copy()
    snap["mid"] = (snap["bid"] + snap["ask"]) / 2
    snap = snap[(snap["ask"] - snap["bid"]) / snap["mid"] <= f["max_rel_spread"]]

    # Pass 1: parity-implied rate per expiry, then one smooth robust curve.
    groups = []
    for exp, g in snap.groupby("expiry"):
        T = years_to_expiry(exp, g["root"].iloc[0], valuation, cfg)
        if f["min_days_to_expiry"] / cfg["data"]["day_count"] <= T <= f["max_years_to_expiry"]:
            groups.append((exp, T, g))
    pts = []
    for exp, T, g in groups:
        F, D = parity_forward(g, int(f["parity_strikes"]))
        if np.isfinite(D) and D > 0:
            pts.append({"expiry": exp, "T": T, "r": -np.log(D) / T})
    pts = pd.DataFrame(pts)
    r0, r1 = rate_curve(pts)
    curve = {"r0": r0, "r1": r1, "n_expiries": int(len(pts))}

    # Pass 2: discount factor from the curve, forward from parity, implied vols.
    rows, expiries = [], []
    for exp, T, g in groups:
        root = g["root"].iloc[0]
        D = float(np.exp(-(r0 + r1 * T) * T))
        lo_d, hi_d = f["discount_factor_range"]
        if not lo_d <= D <= hi_d:
            continue
        F = forward_given_discount(g, D, int(f["parity_strikes"]))
        g = g.assign(k=np.log(g["strike"] / F))
        otm = g[((g["type"] == "call") & (g["k"] >= 0)) | ((g["type"] == "put") & (g["k"] < 0))].copy()
        lo_v, hi_v = f["iv_bounds"]
        for col in ("bid", "mid", "ask"):
            otm[f"w_{col}"] = [implied_total_variance(px / (D * F), k, typ == "call", (lo_v**2 * T, hi_v**2 * T))
                               for px, k, typ in zip(otm[col], otm["k"], otm["type"])]
        otm = otm[np.isfinite(otm["w_mid"])]
        otm = otm.assign(T=T, F=F, D=D, price=otm["mid"] / (D * F))
        n_before = len(otm)
        if f["stale_filter"]["enabled"]:
            otm = otm[~stale_quote_mask(otm, f["stale_filter"]["half_spread_multiple"])]
        if len(otm) < f["min_quotes_per_expiry"]:
            continue
        for col in ("bid", "mid", "ask"):
            otm[f"iv_{col}"] = np.sqrt(otm[f"w_{col}"] / T)
        rows.append(otm)
        expiries.append({"expiry": exp, "root": root, "T": T, "F": F, "D": D, "n_quotes": int(len(otm)),
                         "n_stale_dropped": int(n_before - len(otm))})
    panel = pd.concat(rows, ignore_index=True).sort_values(["T", "k"]).reset_index(drop=True)
    exp_df = pd.DataFrame(expiries).sort_values("T").reset_index(drop=True)
    exp_df = exp_df.merge(pts.rename(columns={"r": "r_parity"})[["expiry", "r_parity"]], on="expiry", how="left")
    return panel, exp_df, curve
