"""Write notebooks/Gatheral_Jacquier_2014_Replication.ipynb (executed afterwards with nbconvert).

The paper's examples, one SSVI surface per theorem and the SPX data preparation are computed live in the notebook.
The calibration takes minutes, so its fitted parameters are read from reports/, written by `python -m svi.run_all`.
Numbers in the prose are {{tokens}} filled from reports/results.json, paper/targets.json and config.yaml by
tools/render.py, the same way the README is built, so no result is typed by hand.

    python tools/make_notebook.py           write the notebook
    python tools/make_notebook.py --check   exit 1 if the notebook's text is out of date (used by the tests)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import nbformat as nbf

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from render import load_context, render_text  # noqa: E402

OUT = ROOT / "notebooks" / "Gatheral_Jacquier_2014_Replication.ipynb"

CELLS = [
("md", """# Arbitrage-free SVI volatility surfaces: a replication of Gatheral & Jacquier (2014)

**Paper:** {{config.paper.citation}}

**The paper's claim.** SVI, a five-parameter formula for one expiry's implied volatility smile, fits equity option
markets well but can describe prices that allow arbitrage. Gatheral and Jacquier give an exact test for that, a
surface family (SSVI) with simple conditions that rule it out, a way to repair a bad smile, and a calibration recipe.
On SPX options they report that, apart from the first expiry, "the fit quality is almost perfect".

**What I did.** I rebuilt every formula from the paper, reproduced its printed examples digit by digit, tested its
theorems on thousands of random surfaces, and ran its calibration recipe on a real SPX option chain
({{results.real.n_expiries}} expiries, {{results.real.n_quotes}} quotes). The test of the "almost perfect" claim,
with its pass mark, was committed in `config.yaml` before I fitted any real data.

**How to read this notebook.** The paper's examples, the theorem checks on single surfaces and the data preparation
run live below. The calibration of all expiries takes several minutes, so its fitted parameters are read from
`reports/`, which `python -m svi.run_all` writes. Every number in the text is filled in from those files when the
notebook is built; none is typed by hand."""),

("code", """import json, sys
from pathlib import Path
ROOT = Path.cwd().parent if Path.cwd().name == "notebooks" else Path.cwd()
sys.path.insert(0, str(ROOT / "src"))

import numpy as np, pandas as pd, matplotlib.pyplot as plt
from IPython.display import Image, display

from svi.config import load_config, load_targets
from svi.formulas import (RawSVI, raw_g, risk_neutral_density, raw_to_jw, jw_to_raw, guaranteed_wing,
                          ssvi_g, ssvi_butterfly_conditions, phi_power_damped)
from svi.arbitrage import grid, min_g
from svi.replicate import vogt_smile, with_wing, optimal_by_boundary, price_sse
from svi.data import load_snapshot, build_panel, root_of
from svi import vizstyle as vs

cfg, targets = load_config(), load_targets()          # every setting, and the numbers transcribed from the paper
res = json.loads((ROOT / "reports" / "results.json").read_text(encoding="utf-8"))
tab = lambda name: pd.DataFrame(res["tables"][name]["rows"])
pd.set_option("display.width", 160)
vs.apply()"""),

("md", """## 1. SVI and the two kinds of arbitrage

Option traders quote implied volatility, but the natural quantity for a whole expiry is the total implied variance
w(k) = σ²(k) T, as a function of log-moneyness k = log(K / F). Raw SVI writes it as

    w(k) = a + b ( ρ (k - m) + sqrt((k - m)² + σ²) )

Each parameter has a job: a sets the overall level, b the steepness of the wings, ρ tilts the smile (the skew), m
shifts it sideways and σ rounds off the bottom. The formula is a hyperbola, so both wings are straight lines in k,
which matches the theory of how implied variance behaves far from the money.

Nothing in the formula guarantees that the prices it implies are free of arbitrage. Two kinds matter:

* Butterfly arbitrage, within one expiry. Option prices must be convex in strike, or a butterfly spread would cost
  less than nothing. Equivalently, the risk-neutral density of the terminal price must be non-negative.
* Calendar arbitrage, across expiries. At a fixed moneyness, total variance must not fall as maturity grows, or a
  calendar spread would have a negative price.

The paper's tool for the first kind is the function g(k) of its equation (2.1), built from w, w' and w''. The density
equals g(k) times a strictly positive factor, so the smile is free of butterfly arbitrage exactly when g(k) ≥ 0 for
every k."""),

("md", """## 2. Design

| Choice | Setting | Why |
|---|---|---|
| Butterfly check | g(k) on k from {{config.replication.check_grid.min}} to {{config.replication.check_grid.max}}, {{config.replication.check_grid.n}} points | SVI wings are straight lines, so a wide grid catches every dip |
| Exact numbers | relative tolerance {{config.replication.tolerance_exact_rel}} | the paper prints seven significant digits |
| Theorem checks | {{config.replication.theorem_check.n_draws}} random SSVI surfaces, seed {{config.replication.theorem_check.seed}} | a theorem should hold on every draw, so one violation is enough to refute it |
| Real data | one SPX chain from Yahoo Finance, stored in `data/` | the paper's 2011 quotes are private; SPX is the same market |
| Calibration | the Section 5.2 recipe: square-root SVI start, then raw SVI per expiry under arbitrage penalties | the paper's own method |
| Claim test | fitted vol inside the bid-ask range for at least {{config.claims.within_spread_share_min:.0%}} of quotes in every expiry after the first | a fixed reading of "almost perfect", written down before fitting |
| Overfitting check | refit with every {{config.calibration.holdout_every}}th strike held out | five parameters per expiry could chase noise |"""),

("md", """## 3. The Vogt smile: an SVI smile with a negative density

Example 3.1 of the paper gives raw SVI parameters, attributed to Axel Vogt, that look like an ordinary smile but imply
arbitrage. They come from `paper/targets.json`. Below I draw the smile, the function g and the density it implies."""),

("code", """p, t = vogt_smile(targets)
k_check = grid(cfg["replication"]["check_grid"])
k = np.linspace(cfg["replication"]["plot_grid"]["min"], cfg["replication"]["plot_grid"]["max"], cfg["replication"]["plot_grid"]["n"])
g = raw_g(p, k)
dens = risk_neutral_density(p.w(k), p.dw(k), p.d2w(k), k)
gmin, gmin_at = min_g(p, k_check)
print(f"raw SVI: {p.as_dict()}, t = {t}")
print(f"lowest g = {gmin:.6f} at k = {gmin_at:.4f}; g < 0 for k in [{k_check[raw_g(p, k_check) < 0].min():.4f}, {k_check[raw_g(p, k_check) < 0].max():.4f}]")

fig, axes = plt.subplots(1, 3, figsize=(12, 3.4))
axes[0].plot(k, np.sqrt(p.w(k) / t) * 100, color=vs.SERIES[0], lw=2); axes[0].set_title("implied vol (%)")
axes[1].plot(k, g, color=vs.SERIES[0], lw=2); axes[1].axhline(0, color=vs.NEUTRAL, lw=1); axes[1].set_title("g(k)")
axes[2].plot(k, dens, color=vs.SERIES[0], lw=2); axes[2].axhline(0, color=vs.NEUTRAL, lw=1); axes[2].set_title("implied density")
for ax in axes:
    ax.set_xlabel("log-moneyness k")
    ax.axvspan(*k_check[raw_g(p, k_check) < 0][[0, -1]], color=vs.CRITICAL, alpha=0.08, lw=0)
plt.tight_layout(); plt.show()"""),

("md", """The smile itself looks harmless, which is the point of the example. But g drops below zero for k between
{{results.replication.vogt.negative_region.0:.4f}} and {{results.replication.vogt.negative_region.1:.4f}} (shaded),
and so is the density there, as the paper's Figure 1 shows (on the density's scale the dip is too small to see, which is why g is the better diagnostic). Someone using this smile would be quoting call
prices that are not convex in strike, and a butterfly spread in that region would pay to be held."""),

("md", """## 4. SVI-JW: parameters a trader can read

Raw SVI's parameters are hard to interpret and change with maturity. The paper's "jump-wings" parameterisation
(SVI-JW) describes the same smile with quantities a trader watches: v, the ATM variance; ψ, the ATM skew; p and c,
the slopes of the put and call wings; and ṽ, the minimum implied variance. Equation (3.5) converts raw SVI to
SVI-JW, and Lemma 3.2 goes back. I convert the Vogt smile and check against the numbers printed in Example 5.1."""),

("code", """j = raw_to_jw(p, t)
back = jw_to_raw(j, t)
paper_jw = {k_: v for k_, v in targets["example51_jw"].items() if not k_.startswith("_")}
display(pd.DataFrame({"paper": paper_jw, "ours": j.as_dict()}).assign(rel_gap=lambda d: (d["ours"] - d["paper"]).abs() / d["paper"].abs()))
print("round trip raw -> JW -> raw, largest parameter change:", max(abs(back.as_dict()[x] - p.as_dict()[x]) for x in "a b rho m sigma".split()))"""),

("md", """All five match to the printed digits, and converting back recovers the raw parameters, so both directions of
the mapping are right."""),

("md", """## 5. The guaranteed repair (Section 5.1)

The idea of the repair: keep what the market pins down well, the ATM variance, the ATM skew and the put wing, and
replace the call wing and the minimum variance with values that cannot produce arbitrage. Section 5.1 gives them in
closed form: c' = p + 2ψ and ṽ' = 4 v p c' / (p + c')². In words, the new smile is chosen so that it is symmetric in
a way that keeps g positive everywhere."""),

("code", """c_safe, vt_safe = guaranteed_wing(j)
p_safe = jw_to_raw(with_wing(j, c_safe, vt_safe), t)
paper_g = {k_: v for k_, v in targets["example51_guaranteed"].items() if not k_.startswith("_")}
display(pd.DataFrame({"paper": paper_g, "ours": {"c": c_safe, "v_tilde": vt_safe}}))
print(f"lowest g of the repaired smile: {min_g(p_safe, k_check)[0]:.4f}")
print(f"Remark 5.1: v(1 - rho^2) = {j.v * (1 - p.rho ** 2):.6f}, v_tilde = {j.v_tilde:.6f}, "
      f"condition v(1 - rho^2) < v_tilde holds: {j.v * (1 - p.rho ** 2) < j.v_tilde}")"""),

("md", """The repaired wing and minimum variance match the paper, and the lowest value of g rises to
{{results.replication.guaranteed.min_g:.4f}}: no arbitrage anywhere. Remark 5.1 says a simpler sufficient condition,
v(1 − ρ²) < ṽ, fails for the Vogt smile; it does, so the paper is right that this smile needs the full repair."""),

("md", """## 6. The "optimal" repair, and the one number I could not reproduce

The guaranteed repair changes the smile more than necessary. Example 5.1 also reports an "optimal" arbitrage-free
choice: keep ṽ, and pick the call wing c that minimises the squared differences in option prices from the original
smile, plus a large penalty for butterfly arbitrage. The paper prints c* = {{targets.example51_optimal.c}}.

Here is how I reasoned about where that optimum must sit. With ṽ fixed, moving c away from the original smile can only
make the price error larger. The original c has arbitrage, the guaranteed c does not, so the smallest move that
removes the arbitrage is the point where the lowest g first touches zero. That is a one-dimensional root-finding
problem, solved below. A direct penalised search over (c, ṽ) in `run_all` lands in the same place."""),

("code", """c_boundary = optimal_by_boundary(j, t, k_check)
k_fit = grid(cfg["replication"]["optimal_fit_grid"])
c_paper, vt_paper = targets["example51_optimal"]["c"], targets["example51_optimal"]["v_tilde"]
pd.DataFrame({"c": [c_boundary, res["replication"]["optimal_price_fit"]["c"], c_paper],
              "lowest g": [min_g(jw_to_raw(with_wing(j, c_boundary, j.v_tilde), t), k_check)[0],
                           res["replication"]["optimal_price_fit"]["min_g"],
                           min_g(jw_to_raw(with_wing(j, c_paper, vt_paper), t), k_check)[0]],
              "price error (sum of squares)": [price_sse(j, t, k_fit, c_boundary, j.v_tilde), res["replication"]["optimal_price_fit"]["sse"],
                                                price_sse(j, t, k_fit, c_paper, vt_paper)]},
             index=["arbitrage boundary (live)", "penalised search (run_all)", "paper's c*"])"""),

("code", """display(Image(str(ROOT / "figures" / "fig1_vogt_repair.png")))"""),

("md", """The boundary is at c = {{results.replication.optimal_boundary.c:.5f}}, {{results.optimal_c_rel_gap:.1%}} away
from the paper's c*. The paper's choice is strictly inside the arbitrage-free region (its lowest g is
{{results.replication.paper_optimal_min_g:.4f}}, not zero), and its price error is
{{results.replication.paper_sse_excess_pct:.1f}}% larger than the boundary's. The paper does not say which strikes or
weights its objective used, so a different objective could explain the gap. Its ṽ* matches because it is the
original ṽ unchanged. I count this as not reproduced and say so."""),

("md", """## 7. SSVI and its theorems

SSVI describes a whole surface with one formula: w(k, θ) = θ/2 (1 + ρφk + sqrt((φk + ρ)² + 1 − ρ²)), where θ is the ATM
total variance of each expiry and φ(θ) controls how the smile flattens with maturity. The paper proves:

* Theorem 4.1: no calendar arbitrage if θ φ(θ) does not fall with θ and does not grow too fast.
* Theorem 4.2: no butterfly arbitrage if θφ(1 + |ρ|) < 4 and θφ²(1 + |ρ|) ≤ 4.
* Lemma 4.2: the first of those two conditions is also necessary.
* Remark 4.4: the family φ(θ) = η / (θ^γ (1 + θ)^(1 − γ)) with η(1 + |ρ|) ≤ 2 is free of static arbitrage.

A theorem cannot be proved by examples, but it can be refuted by one. So the full run draws
{{results.theorems.n_draws}} random surfaces that satisfy Theorem 4.2 and checks g on each; then it pushes each one
past the first condition to test Lemma 4.2. First, one surface of each kind, live:"""),

("code", """theta, rho = 0.04, -0.7
s = theta * (1 + abs(rho))
phi_limit = min(4 / s, np.sqrt(4 / s))                        # largest phi allowed by Theorem 4.2
z = np.linspace(-cfg["replication"]["theorem_check"]["k_max_scaled"], cfg["replication"]["theorem_check"]["k_max_scaled"],
                cfg["replication"]["theorem_check"]["n_k"])
rows = []
for label, phi in [("inside Theorem 4.2", 0.95 * phi_limit), ("past condition 1 (Lemma 4.2)", 1.5 * 4 / s)]:
    c1, c2 = ssvi_butterfly_conditions(theta, rho, phi)
    rows.append({"surface": label, "phi": phi, "condition 1": bool(c1), "condition 2": bool(c2),
                 "lowest g": float(np.min(ssvi_g(z / phi, theta, rho, phi)))})
pd.DataFrame(rows).set_index("surface")"""),

("md", """Inside the conditions g stays positive; past the first condition it goes negative, as Lemma 4.2 says it
must. The full Monte Carlo run:"""),

("code", """tab("theorems")"""),

("md", """Theorem 4.2 holds on all {{results.theorems.n_draws}} draws ({{results.theorems.theorem42_violations}}
violations; the lowest g is {{results.theorems.theorem42_min_g:.4f}}), and every surface pushed past condition 1 has
arbitrage, which is Lemma 4.2.

Remark 4.4 is where the paper overstates. Its calendar half holds in every draw. Its butterfly half needs γ ≤ 1/2.
With γ > 1/2, θφ(θ)² behaves like θ^(1 − 2γ), which grows without bound as θ goes to zero, so at short enough expiries
Theorem 4.2's second condition must fail. It is only a sufficient condition, so failing it does not prove arbitrage;
checking g directly does: {{results.theorems.remark44.gamma_gt_half.actual_butterfly_arbitrage}} of
{{results.theorems.remark44.gamma_gt_half.draws}} draws with γ > 1/2 have a negative density somewhere. The cell
below shows one of each, using the paper's family. The paper's own calibration in Section 5.3 uses γ = 1/2, which is
safe."""),

("code", """r44 = cfg["replication"]["remark44_check"]
thetas = np.geomspace(r44["theta_min"], r44["theta_max"], r44["n_theta"])
rows = []
for gamma in (0.4, 0.8):
    eta = 0.9 * 2 / (1 + abs(rho))                            # inside Remark 4.4's bound eta (1 + |rho|) <= 2
    phis = phi_power_damped(thetas, eta, gamma)
    worst = min(float(np.min(ssvi_g(z / ph, th, rho, ph))) for th, ph in zip(thetas, phis))
    rows.append({"gamma": gamma, "largest theta phi^2 (1+|rho|)": float(np.max(thetas * phis ** 2 * (1 + abs(rho)))),
                 "lowest g over all expiries": worst})
pd.DataFrame(rows).set_index("gamma")"""),

("md", """## 8. Real data: an SPX option chain

### Why SPX, and what the data looks like

The paper calibrates to SPX options from 15 September 2011, supplied privately. Those quotes are not public, so I use
the same market today: a full SPX chain with bids and asks from Yahoo Finance, stored in `data/` so every run uses
the same file. The paper's test is about whether SVI can fit a liquid index smile; SPX is the most liquid one there
is."""),

("code", """snap, meta = load_snapshot(cfg)
display(pd.Series(meta))
snap.assign(root=snap["contractSymbol"].map(root_of)).groupby("root").agg(
    quotes=("strike", "size"), expiries=("expiry", "nunique"))"""),

("md", """### Preparing the quotes

Each step below has a reason that comes from how SPX options trade.

1. Root. Most expiries list PM-settled SPXW contracts, which settle on the 4 pm close; the third-Friday SPX contracts
   settle on the next morning's opening print. Where both exist I use SPXW, and time to expiry runs to the right
   settlement time.
2. Discount factors and forwards from put-call parity, C − P = D (F − K). The slope of C − P in strike gives the
   discount factor of each expiry. Short expiries give very noisy rates (a few cents of quote error over a few days is
   a large rate), so all expiries are pooled into one robust (Huber) line r(T) = r0 + r1 T, which down-weights the wild
   points, and each expiry's forward is read from parity with that discount factor.
3. Out-of-the-money quotes only (calls above the forward, puts below), because they are the liquid ones, converted to
   Black-76 implied vols at the bid, the mid and the ask.
4. Stale quotes. Yahoo quotes are not synchronised, and some are left over from earlier in the day. A quote is dropped
   if its price breaks monotonicity or convexity in strike by more than one half-spread. That test needs no model.

The function `build_panel` does all four. It takes under a minute, so it runs live here, and the last line checks the
result against the panel stored by the full run."""),

("code", """panel, expiries, curve = build_panel(snap, meta, cfg)
print(f"rate line r(T) = {curve['r0']:.4f} + ({curve['r1']:.4f}) T from {curve['n_expiries']} expiries")
print(f"{len(panel)} quotes on {len(expiries)} expiries, {expiries['n_stale_dropped'].sum()} stale quotes dropped")
stored = pd.read_csv(ROOT / "reports" / "iv_panel.csv")
print("same quotes and implied vols as the stored panel:",
      len(stored) == len(panel) and np.allclose(stored["iv_mid"].to_numpy(), panel["iv_mid"].to_numpy(), rtol=1e-6))

fig, ax = plt.subplots(figsize=(7.5, 3.6))
ax.scatter(expiries["T"], 100 * expiries["r_parity"], s=18, color=vs.NEUTRAL, label="parity rate of one expiry")
T_line = np.linspace(0, expiries["T"].max(), 50)
ax.plot(T_line, 100 * (curve["r0"] + curve["r1"] * T_line), color=vs.SERIES[0], lw=2, label="robust line used")
ax.set_ylim(-2, 10); ax.set_xlabel("years to expiry"); ax.set_ylabel("rate (%)"); ax.legend(frameon=False)
ax.set_title("Put-call parity rate of each expiry")
plt.show()"""),

("md", """The parity rates of the shortest expiries scatter widely (a few fall outside the axis), which is why no single expiry
sets its own rate. The plot also shows a weakness of this design: pooling every expiry lets the noisy short end and one
low point near 1.5 years tilt the line down, so at the long end it sits below the cluster of long-dated parity rates.
That makes the longest forwards slightly wrong. The line was part of the pre-registered design, so I left it here;
in the next project (Longstaff & Schwartz) the line is fitted only to expiries of at least 0.2 years for this reason.
This leaves {{results.real.n_expiries}} expiries from
T = {{results.real.T_min:.4f}} to {{results.real.T_max:.3f}} years."""),

("md", """## 9. The calibration recipe (Section 5.2)

The paper's recipe, which I followed step by step:

1. Fit square-root SVI (SSVI with φ = η / sqrt(θ)) to all expiries at once. It has only two parameters for the whole
   surface and is free of arbitrage by construction, so it gives a sensible starting smile for every expiry. ATM
   variances are first made increasing in T, which calendar arbitrage requires.
2. Refit each expiry with raw SVI, shortest first, minimising squared price differences, with large penalties for
   g < 0 and for dropping below the previous expiry's smile. I raise the penalty weight step by step from
   {{config.calibration.penalty_path.0:.0e}} to {{config.calibration.penalty_path.4:.0e}}, each solve starting where the
   last one ended; one huge penalty from the start stalls the optimiser.
3. If any butterfly violation is left, apply the Section 5.1 repair to the offending wing.

For comparison, every expiry is also fitted with SVI and no arbitrage penalties at all ("unconstrained"). The full
recipe takes several minutes, so the fitted parameters are read from `reports/svi_params.csv`. Here are two expiries,
the first and one near three months, with each quote's bid-ask range:"""),

("code", """params = pd.read_csv(ROOT / "reports" / "svi_params.csv")
show = [params["expiry"].iloc[0], params.iloc[(params["T"] - 0.25).abs().argmin()]["expiry"]]
fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
for ax, exp in zip(axes, show):
    q = stored[stored["expiry"] == exp]
    row = params[params["expiry"] == exp].iloc[0]
    kk = np.linspace(q["k"].min(), q["k"].max(), 300)
    ax.vlines(q["k"], 100 * q["iv_bid"], 100 * q["iv_ask"], color=vs.NEUTRAL, lw=1.2, label="bid-ask range")
    ax.scatter(q["k"], 100 * q["iv_mid"], s=6, color=vs.NEUTRAL, zorder=1, label="mid quote")
    for name, colour, label in (("svi", vs.SERIES[0], "arbitrage-free SVI"), ("free", vs.SERIES[1], "unconstrained SVI")):
        fit = RawSVI(*(row[f"{name}_{x}"] for x in ("a", "b", "rho", "m", "sigma")))
        ax.plot(kk, 100 * np.sqrt(fit.w(kk) / row["T"]), color=colour, lw=1.8, label=label)
    ax.set_title(f"{exp} (T = {row['T']:.3f} years)"); ax.set_xlabel("log-moneyness k"); ax.set_ylabel("implied vol (%)")
axes[0].legend(frameon=False)
plt.tight_layout(); plt.show()"""),

("md", """## 10. How good is the fit?

All errors are in volatility points, so 1 means one percentage point of implied volatility."""),

("code", """display(tab("summary"))
for f in ("fig2_spx_slices.png", "fig3_total_variance.png", "fig4_fit_quality.png"):
    display(Image(str(ROOT / "figures" / f)))"""),

("code", """tab("expiries")"""),

("md", """The arbitrage-free fit has a median error of {{results.real.svi_rmse_median:.2f}} vol points per expiry; the
unconstrained fit gets {{results.real.free_rmse_median:.2f}}. But all {{results.real.n_free_with_arbitrage}}
unconstrained fits imply a negative density somewhere, so their better fit is partly bought with arbitrage. That is
the paper's central point, and it holds here: the recipe removes the arbitrage, at a cost of
{{results.real.rmse_cost_median:.2f}} vol points of median error.

Most of the error sits in the deep put wing (figure 2). The paper's objective uses unweighted price differences, and
deep out-of-the-money puts have tiny prices, so they barely count in the fit even though their vol errors are
large."""),

("md", """## 11. The pre-registered test of "almost perfect"

Section 5.4 says that "with the sole exception of the first expiration, the fit quality is almost perfect". That
sentence has to be turned into a test before it can fail, so I wrote one down before fitting: the fitted vol must lie
inside the bid-ask range for at least {{config.claims.within_spread_share_min:.0%}} of quotes in every expiry except
the first."""),

("code", """pd.Series({k_: v for k_, v in res["real"]["claim"].items() if k_ != "failing_expiries"})"""),

("md", """The claim fails: {{results.real.claim.n_rest_failing}} of {{results.real.claim.n_rest}} expiries after the first
fall below the bar, and the median share of quotes inside the spread is
{{results.real.claim.rest_median_within_spread:.0%}}. In {{results.real.n_err_above_half_spread}} of
{{results.real.n_expiries}} expiries even the median error is larger than the median half-spread. The first expiry,
which the paper singles out as the bad one, has {{results.real.claim.first_expiry_within_spread:.0%}} of its quotes
inside the spread here, so it {{results.real.claim.first_is_worst?is the worst here too|is not the worst here}}.

Two things could make the test unfair, so I checked both. First, the weighting: rerunning the recipe with each price
error divided by that quote's own half-spread cuts the median error to
{{results.real.spread_weighted.svi_rmse_median:.2f}} vol points, but {{results.real.spread_weighted.n_rest_failing}}
of {{results.real.spread_weighted.n_rest}} expiries still fail. The weighting moves the error around the smile; it
does not remove it. Second, the spreads: these SPX spreads are very tight (median half-spread
{{results.real.half_spread_median:.2f}} vol points), and five parameters cannot sit inside them across hundreds of
strikes. I cannot compare with the paper's 2011 spreads, which it does not report. So the honest conclusion is narrower than "the paper is wrong": on a 2026 SPX chain,
SVI's fit is good but not inside the bid-ask range, and the paper's sentence does not survive a precise reading."""),

("md", """## 12. Arbitrage left in the final surface

The recipe is meant to leave no arbitrage, so I measured what remains.

* Butterfly: {{results.real.repairs.none}} expiries needed no repair, {{results.real.repairs.call_wing}} had the call
  wing repaired, {{results.real.repairs.put_wing}} the put wing and {{results.real.repairs.both_wings}} both. In
  {{results.real.repairs.unrepaired}} expiries a tiny negative g remains that the wing repair cannot remove (the worst
  is {{results.real.svi_min_g_worst:.4f}}).
* Calendar: inside the quoted strikes, the most a shorter expiry sits above a longer one is
  {{results.real.max_calendar_gap_quoted:.2e}} in total variance. Outside the quotes
  {{results.real.n_crossed_full_line}} neighbouring pairs still cross; the paper handles that region by extrapolating
  with SSVI (Section 5.3), which I did not implement.

## 13. Overfitting check

Five parameters per expiry could chase noise in the quotes. To check, the whole recipe is rerun with every
{{results.real.holdout.every}}th strike left out, and the error is measured on the left-out quotes."""),

("code", """pd.DataFrame({k_: v for k_, v in res["real"]["holdout"].items() if k_ != "every"}).T"""),

("md", """The error on held-out quotes is {{results.real.holdout.svi.holdout_rmse:.2f}} vol points against
{{results.real.holdout.svi.in_sample_rmse:.2f}} in sample (pooled over all quotes, which is why these differ from the
per-expiry medians above). Held-out error is no worse, so the fit is not overfitting."""),

("md", """## 14. Extension: does the ATM skew fall like 1/sqrt(T)?

Square-root SVI, the paper's starting surface, builds in an ATM skew that falls like T^(−1/2). That is a testable
statement about the market, and the fitted smiles let me test it. The skew of each fitted expiry is ψ / sqrt(T)
(ψ in SVI-JW is the skew scaled by sqrt(T)). Regressing log |skew| on log T across expiries gives the power, and a
bootstrap over expiries gives its uncertainty."""),

("code", """display(pd.Series(res["real"]["skew"]))
display(Image(str(ROOT / "figures" / "fig5_skew_scaling.png")))"""),

("md", """The fitted power is {{results.real.skew.slope:.3f}}, with a {{config.extension.ci_level:.0%}} interval of
[{{results.real.skew.ci_low:.3f}}, {{results.real.skew.ci_high:.3f}}], which
{{results.real.skew.sqrt_svi_inside_ci?includes|excludes}} the square-root value of −1/2. The skew decays more slowly
than square-root SVI assumes, and the points do not lie on one straight line either: flatter than the fit at the
shortest expiries and steeper at the longest. A single power law is a summary, not a law."""),

("md", """## 15. What matched and what did not

| Paper | This replication |
|---|---|
| SVI-JW numbers, guaranteed wing, Remark 5.1 | reproduced to every printed digit ({{results.n_exact_match}} of {{results.n_exact}}) |
| Optimal wing c* | not reproduced; the optimum here is the arbitrage boundary, {{results.optimal_c_rel_gap:.1%}} away |
| Theorem 4.2, Lemma 4.2 | hold on every random draw |
| Remark 4.4 | holds only for γ ≤ 1/2 |
| "Fit quality almost perfect" on SPX | fails the pre-registered test in {{results.real.claim.n_rest_failing}} of {{results.real.claim.n_rest}} expiries |
| The recipe removes arbitrage that unconstrained fits contain | yes, at {{results.real.rmse_cost_median:.2f}} vol points of median error |

**Changes after pre-registration.** The design commit fixed the paper targets, the tolerances and the claim threshold.
After the first real-data run I changed the optimiser's handling of the penalties (smooth penalties applied by
continuation, residuals divided by one constant per expiry), extended the wing repair to the put wing, limited the
calendar penalty to the quoted strikes as the paper does, added the stale-quote filter, and corrected the skew
definition in the extension to ψ / sqrt(T). The claim threshold did not change. Each change is listed with its reason
in `README.md`.

**Limitations.** One snapshot on one day, a half session on Christmas Eve; the paper also used one day, but another day
will give different numbers. Yahoo quotes are delayed and not synchronised. The SSVI extrapolation of Section 5.3 is
not implemented, so calendar arbitrage is controlled only within the quoted strikes."""),
]


def build(ctx: dict) -> nbf.NotebookNode:
    cells = []
    for kind, text in CELLS:
        if kind == "md":
            cells.append(nbf.v4.new_markdown_cell(render_text(text, ctx)))
        else:
            cells.append(nbf.v4.new_code_cell(text))
    nb = nbf.v4.new_notebook(cells=cells)
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    return nb


def markdown_of(nb) -> list[str]:
    return [c["source"] for c in nb["cells"] if c["cell_type"] == "markdown"]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    nb = build(load_context(ROOT))
    if args.check:
        current = nbf.read(OUT, as_version=4) if OUT.exists() else None
        if current is None or markdown_of(current) != markdown_of(nb):
            print("out of date:", OUT.relative_to(ROOT))
            sys.exit(1)
        print("up to date")
    else:
        OUT.parent.mkdir(exist_ok=True)
        nbf.write(nb, OUT)
        print(OUT.relative_to(ROOT))
