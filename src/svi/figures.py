"""Figures for the README, the notebook and the project page. Every input comes from the pipeline's outputs."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import vizstyle as vs
from .arbitrage import grid
from .formulas import JumpWings, RawSVI, jw_to_raw, raw_g
from .replicate import with_wing

vs.apply()


def fig_vogt(rep: dict, targets: dict, cfg: dict, out) -> None:
    """Paper Figures 1-2: the Vogt smile, the guaranteed repair, the paper's 'optimal' and our optimum."""
    k = grid(cfg["replication"]["plot_grid"])
    t = rep["vogt"]["t"]
    j = JumpWings(**rep["jw"])
    curves = [("Vogt smile (Example 3.1)", RawSVI(**rep["vogt"]["raw"]), vs.SERIES[0], "-"),
              ("Guaranteed repair (Section 5.1)", jw_to_raw(with_wing(j, rep["guaranteed"]["c"],
                                                                      rep["guaranteed"]["v_tilde"]), t), vs.SERIES[1], "--"),
              ("Paper's optimal c*", jw_to_raw(with_wing(j, targets["example51_optimal"]["c"],
                                                         targets["example51_optimal"]["v_tilde"]), t), vs.SERIES[2], ":"),
              ("Our optimal c* (boundary)", jw_to_raw(with_wing(j, rep["optimal_boundary"]["c"], j.v_tilde), t),
               vs.INK, "-.")]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for label, p, col, ls in curves:
        lw = 1.4 if col == vs.INK else 2.0
        ax[0].plot(k, p.w(k), color=col, ls=ls, lw=lw, label=label)
        ax[1].plot(k, raw_g(p, k), color=col, ls=ls, lw=lw)
    ax[1].axhline(0, color=vs.CRITICAL, lw=1)
    ax[1].text(k[0], 0.02, "g < 0 means a negative density", color=vs.INK_2, fontsize=8)
    ax[0].set(title="Total variance w(k)", xlabel="log-strike k", ylabel="w")
    ax[1].set(title="Butterfly function g(k)", xlabel="log-strike k", ylabel="g")
    ax[0].legend(loc="upper left")
    fig.savefig(out)
    plt.close(fig)


def fig_slices(panel: pd.DataFrame, fit: dict, per_slice: pd.DataFrame, n: int, out) -> None:
    """Paper Figure 4 analogue: bid / ask implied vols and the arbitrage-free SVI fit for a spread of expiries."""
    Ts = sorted(panel["T"].unique())
    idx = np.unique(np.round(np.linspace(0, len(Ts) - 1, n)).astype(int))
    cols = 4
    rows = int(np.ceil(len(idx) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(13, 3.1 * rows))
    for ax, i in zip(axes.flat, idx):
        g = panel[panel["T"] == Ts[i]].sort_values("k")
        kk = np.linspace(g["k"].min(), g["k"].max(), 300)
        ax.scatter(g["k"], 100 * g["iv_bid"], s=8, color=vs.SERIES[1], label="bid", zorder=3)
        ax.scatter(g["k"], 100 * g["iv_ask"], s=8, color=vs.SERIES[0], label="ask", zorder=3)
        ax.plot(kk, 100 * np.sqrt(fit["svi_slices"][i].w(kk) / Ts[i]), color=vs.INK, lw=1.6, label="SVI fit")
        r = per_slice.iloc[i]
        ax.set_title(f"{r['expiry']}  (T = {Ts[i]:.3f})", fontsize=9.5)
        ax.text(0.98, 0.95, f"inside spread {100 * r['svi_within_spread']:.0f}%", transform=ax.transAxes,
                ha="right", va="top", fontsize=8, color=vs.INK_2)
        ax.set_xlabel("log-strike k")
        ax.set_ylabel("implied vol (%)")
    for ax in list(axes.flat)[len(idx):]:
        ax.set_visible(False)
    axes.flat[0].legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def fig_surface(panel: pd.DataFrame, fit: dict, out) -> None:
    """Total variance by expiry: slices must not cross (no calendar arbitrage)."""
    Ts = sorted(panel["T"].unique())
    colors = vs.ramp(len(Ts))
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    k = np.linspace(panel["k"].min(), panel["k"].max(), 400)
    for T, p, c in zip(Ts, fit["svi_slices"], colors):
        ax.plot(k, p.w(k), color=c, lw=1.0)
    ax.set(title="Fitted total variance w(k, T), one line per expiry (darker = longer)", xlabel="log-strike k",
           ylabel="total variance w")
    fig.savefig(out)
    plt.close(fig)


def fig_quality(per_slice: pd.DataFrame, per_spread: pd.DataFrame, out) -> None:
    """Fit error against the bid-ask half-spread, and the share of quotes the fit sits inside."""
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4))
    T = per_slice["T"]
    ax[0].plot(T, per_slice["svi_median_abs_err"], "o-", color=vs.SERIES[0], ms=4, label="arbitrage-free SVI: median |error|")
    ax[0].plot(T, per_slice["half_spread"], "s--", color=vs.NEUTRAL, ms=4, label="median half bid-ask spread")
    ax[0].set(xscale="log", title="Error vs spread, in vol points", xlabel="years to expiry (log)", ylabel="vol points")
    ax[0].legend()
    ax[1].plot(T, 100 * per_slice["svi_within_spread"], "o-", color=vs.SERIES[0], ms=4,
               label="arbitrage-free SVI, paper weighting")
    ax[1].plot(T, 100 * per_spread["svi_within_spread"], "s--", color=vs.SERIES[1], ms=4,
               label="arbitrage-free SVI, spread weighting")
    ax[1].plot(T, 100 * per_slice["free_within_spread"], "^-", color=vs.SERIES[2], ms=4, label="unconstrained SVI")
    ax[1].set(xscale="log", ylim=(0, 100), title="Quotes with the fit inside the bid-ask range",
              xlabel="years to expiry (log)", ylabel="% of quotes")
    ax[1].legend()
    fig.savefig(out)
    plt.close(fig)


def fig_skew(per_slice: pd.DataFrame, skew: dict, book: dict, targets: dict, cfg: dict, out) -> None:
    """ATM vol skew against expiry, log-log: the 2026 SPX fits, Gatheral's 2005 SPX table, and slope -1/2."""
    tmin = cfg["extension"]["skew_min_years"]
    d = per_slice[(per_slice["T"] >= tmin) & (per_slice["atm_vol_skew"] < 0)]
    b = targets["book_table31"]
    bT = np.asarray(b["T_years"])
    bs = -np.asarray(b["atm_variance_skew"]) / (2 * np.sqrt(np.asarray(b["atm_variance"])))
    keep = bT >= tmin
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for T, s, res, colour, name in ((d["T"].to_numpy(), -d["atm_vol_skew"].to_numpy(), skew, vs.SERIES[0], "SPX 2026 (this fit)"),
                                     (bT[keep], bs[keep], book, vs.SERIES[1], "SPX 2005 (Gatheral, Table 3.1)")):
        x, y = np.log(T), np.log(s)
        slope, icpt = np.polyfit(x, y, 1)
        xx = np.linspace(x.min(), x.max(), 50)
        ax.scatter(T, s, s=18, color=colour, zorder=3,
                   label=f"{name}: slope {res['slope']:.2f} [{res['ci_low']:.2f}, {res['ci_high']:.2f}]")
        ax.plot(np.exp(xx), np.exp(icpt + slope * xx), color=colour, lw=1.6)
    x, y = np.log(d["T"].to_numpy()), np.log(-d["atm_vol_skew"].to_numpy())
    xx = np.linspace(x.min(), x.max(), 50)
    ax.plot(np.exp(xx), np.exp(y.mean() - 0.5 * (xx - x.mean())), color=vs.NEUTRAL, ls="--", lw=1.4,
            label="square-root SVI: slope -0.5")
    ax.set(xscale="log", yscale="log", title="ATM volatility skew |d sigma / dk| against expiry",
           xlabel="years to expiry (log)", ylabel="|ATM vol skew| (log)")
    ax.legend(loc="lower left", fontsize=8.5)
    fig.savefig(out)
    plt.close(fig)
