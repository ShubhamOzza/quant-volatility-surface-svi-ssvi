# Can SVI fit a real option smile without allowing arbitrage?

<!-- README.md is generated from README.template.md by tools/render.py. Edit the template, not README.md. -->

A replication of Gatheral and Jacquier (2014), "Arbitrage-free SVI volatility surfaces" (*Quantitative Finance*
14(1), [arXiv:1204.0646]({{config.paper.url}})), done for my MS FinTech portfolio at UT Dallas.

The paper shows how to test an SVI smile for arbitrage, gives a surface family (SSVI) with conditions that rule it
out, repairs a bad smile, and says that on SPX options its calibration recipe fits "almost perfectly" after the first
expiry. I rebuilt it from the formulas up, reproduced its printed examples, tested its theorems on
{{results.theorems.n_draws}} random surfaces and ran its recipe on a real SPX chain ({{results.real.n_expiries}}
expiries, {{results.real.n_quotes}} quotes from {{results.snapshot.spot_date}}). I added a pre-registered test of the
fit claim, an unconstrained baseline, a holdout refit, a test of how the skew falls with maturity, and two checks from
Gatheral's book *The Volatility Surface*.

Start with the notebook: [`notebooks/Gatheral_Jacquier_2014_Replication.ipynb`](notebooks/Gatheral_Jacquier_2014_Replication.ipynb).
It explains every step. Every number here and there is read from `reports/results.json`, and the tests fail if either
falls out of date. Project page: {{config.project.pages}}

## Results in one table

| | |
|---|---|
| Closed-form numbers from the paper reproduced (7 significant digits) | **{{results.n_exact_match}} of {{results.n_exact}}** |
| Paper's "optimal" repaired wing c* | **not reproduced**: ours {{results.replication.optimal_boundary.c:.5f}} vs paper {{targets.example51_optimal.c}} ({{results.optimal_c_rel_gap:.1%}} apart) |
| Theorem 4.2 on {{results.theorems.n_draws}} random SSVI surfaces | {{results.theorems.theorem42_violations}} violations |
| Remark 4.4 (power-law SSVI is arbitrage-free) | holds for gamma <= 1/2; for gamma > 1/2, {{results.theorems.remark44.gamma_gt_half.actual_butterfly_arbitrage}} of {{results.theorems.remark44.gamma_gt_half.draws}} draws have butterfly arbitrage |
| Real data | SPX, {{results.real.n_expiries}} expiries, {{results.real.n_quotes}} quotes, snapshot {{results.snapshot.spot_date}} |
| Arbitrage-free SVI fit, median RMSE per expiry | {{results.real.svi_rmse_median:.2f}} vol points (unconstrained SVI: {{results.real.free_rmse_median:.2f}}) |
| Unconstrained SVI fits with butterfly arbitrage | **{{results.real.n_free_with_arbitrage}} of {{results.real.n_expiries}}** |
| Paper's claim "fit quality almost perfect after the first expiry" (pre-registered test) | **fails**: {{results.real.claim.n_rest_failing}} of {{results.real.claim.n_rest}} expiries below the {{results.real.claim.threshold:.0%}} bar |
| Lee's bound of {{targets.lee_moment_bound.max_wing_slope}} on the wing slopes (added in the recheck) | arbitrage-free fits: {{results.real.lee.svi.n_above}} of {{results.real.lee.svi.n}} above; unconstrained: {{results.real.lee.free.n_above}} of {{results.real.lee.free.n}} |
| ATM skew power (square-root SVI assumes -0.5) | 2026: {{results.real.skew.slope:.2f}}; Gatheral's 2005 SPX table: {{results.real.book_skew.slope:.2f}} |

The closed-form mathematics replicates and the real-data claim does not. The notebook's Re-evaluation section goes
through what replicates, what does not and why, in order of how much I think each reason matters.

## 1. What the paper says

SVI ("stochastic volatility inspired") writes the total implied variance of one expiry as a function of
log-strike k = log(K/F):

    w(k) = a + b ( rho (k - m) + sqrt((k - m)^2 + sigma^2) )

Five parameters fit most equity smiles well, but nothing in the formula stops the implied density from going
negative (butterfly arbitrage) or two expiries from crossing (calendar arbitrage). The paper gives:

1. **A test for butterfly arbitrage.** The density is non-negative exactly when the function g(k) of equation
   (2.1) is non-negative. Example 3.1 (the "Vogt smile") is an SVI smile whose g dips below zero.
2. **SSVI**, a surface family w(k, theta_t) = theta_t/2 (1 + rho phi k + sqrt((phi k + rho)^2 + 1 - rho^2)),
   with simple conditions on phi (Theorems 4.1 and 4.2) that rule out both kinds of arbitrage.
3. **A repair for a bad smile** (Section 5.1): keep the ATM variance, skew and put wing, and replace the call wing
   and minimum variance with values that are guaranteed arbitrage-free. Example 5.1 does this to the Vogt smile
   and prints the numbers.
4. **A calibration recipe** (Section 5.2): fit square-root SVI to all expiries first, then refit each expiry with
   raw SVI under large arbitrage penalties. On SPX quotes from 15 September 2011 the paper reports that, apart from
   the first expiry, "the fit quality is almost perfect".

## 2. Exact replication of the printed numbers

The Vogt smile's raw parameters are taken from equation (3.8). Everything else is computed.

{{table:replication}}

* The Vogt smile's g is negative for k in [{{results.replication.vogt.negative_region.0:.4f}},
  {{results.replication.vogt.negative_region.1:.4f}}], lowest {{results.replication.vogt.min_g:.6f}} at
  k = {{results.replication.vogt.min_g_at_k:.4f}} (Figure 1). The guaranteed repair lifts the minimum of g to
  {{results.replication.guaranteed.min_g:.4f}}.
* Remark 5.1: v(1 - rho^2) = {{results.replication.remark51.lhs_v_1_minus_rho2:.6f}} against
  v_tilde = {{results.replication.remark51.rhs_v_tilde:.6f}}, so the condition
  {{results.replication.remark51.condition_holds?holds|fails}} for the Vogt smile, as the paper says.

![Vogt smile and its repairs](figures/fig1_vogt_repair.png)

### The one printed number that does not reproduce

The paper's "optimal" repair keeps v_tilde and picks the call wing c by least squares on option prices plus a
large butterfly penalty. With v_tilde fixed, moving c away from the original smile only increases the price
error, so the optimum is the smallest move that removes the arbitrage: the point where min g reaches zero.
That boundary is at c = {{results.replication.optimal_boundary.c:.5f}}. A direct penalised Nelder-Mead search over
(c, v_tilde) lands at the same place: c = {{results.replication.optimal_price_fit.c:.5f}}.

The paper's c* = {{targets.example51_optimal.c}} lies strictly inside the arbitrage-free region (its min g is
{{results.replication.paper_optimal_min_g:.4f}}, not zero) and its price error is
{{results.replication.paper_sse_excess_pct:.1f}}% larger than the boundary's. The paper does not state the strike
grid or weights of its objective, so a different objective could explain the gap. Its v_tilde* matches because
it equals the original v_tilde.

## 3. The theorems, tested numerically

{{table:theorems}}

Remark 4.4 says that phi(theta) = eta / (theta^gamma (1 + theta)^(1 - gamma)) with eta (1 + |rho|) <= 2 gives a
surface free of static arbitrage. The calendar half holds in every draw. The butterfly half needs gamma <= 1/2:
with gamma > 1/2, theta phi(theta)^2 grows without bound as theta goes to 0, so Theorem 4.2's second condition
fails at short expiries and the density does go negative. The paper's own example in Section 5.3 uses
gamma = 1/2, which is safe.

## 4. Real data: an SPX option chain

**Data.** The paper used 3pm SPX quotes from 15 September 2011 supplied privately; they are not public. This
project uses the same kind of data, a full SPX chain with bids and asks, downloaded from Yahoo Finance and stored
in `data/` (last trade {{results.snapshot.last_trade_utc}}, spot {{results.snapshot.spot_close:.2f}}). Each run
re-reads that file, so the numbers are reproducible; `--refresh` downloads a new chain.

**Preparation** (all settings in `config.yaml`):
* PM-settled SPXW contracts where listed, AM-settled SPX otherwise; time to expiry to the settlement time.
* Discount factors from a Huber regression line through the put-call-parity rates of all expiries:
  r(T) = {{results.real.rate_curve.r0:.4f}} + ({{results.real.rate_curve.r1:.4f}}) T. Forwards from parity
  with that discount factor.
* Out-of-the-money quotes only, Black-76 implied vols at bid, mid and ask.
* {{results.real.n_stale_dropped}} stale quotes removed because their prices broke monotonicity or convexity
  in strike by more than one half-spread (a model-free test).

This leaves {{results.real.n_expiries}} expiries from T = {{results.real.T_min:.4f}} to
{{results.real.T_max:.3f}} years ({{results.real.first_expiry}} to {{results.real.last_expiry}}).

**Calibration**, following Section 5.2: square-root SVI (rho = {{results.real.sqrt_ssvi.rho:.3f}},
eta = {{results.real.sqrt_ssvi.eta:.3f}}) on all expiries as the start; then raw SVI expiry by expiry, shortest
first, minimising squared price errors plus penalties for g < 0 and for falling below the previous expiry. The
paper's recipe names only the calendar penalty (its Definition 5.1 crossedness); the butterfly penalty and the final
repair are mine, because Section 5.3 takes the fitted smiles to be free of butterfly arbitrage.
Penalty weights rise from {{config.calibration.penalty_path.0:.0e}} to {{config.calibration.penalty_path.4:.0e}},
each solve starting from the last. Any butterfly violation left over is removed with the paper's own Section 5.1
wing repair.

{{table:summary}}

![SPX smiles](figures/fig2_spx_slices.png)

![Total variance surface](figures/fig3_total_variance.png)

![Fit quality](figures/fig4_fit_quality.png)

<details><summary>Every expiry</summary>

{{table:expiries}}

RMSE and half-spread in vol points. min g is the smallest value of g(k) on the check grid; negative means a negative density.

</details>

### Was the fit "almost perfect"?

The test was fixed before the real data was fitted (commit "Pre-register the Gatheral & Jacquier (2014)
replication design"): the fitted vol must lie inside the bid-ask range for at least
{{results.real.claim.threshold:.0%}} of quotes in every expiry except the first.

* Expiries after the first that fail: **{{results.real.claim.n_rest_failing}} of {{results.real.claim.n_rest}}**.
  In {{results.real.n_err_above_half_spread}} of {{results.real.n_expiries}} expiries the median error is larger than
  the median half-spread.
  Median share inside the spread: {{results.real.claim.rest_median_within_spread:.0%}}.
* The first expiry has {{results.real.claim.first_expiry_within_spread:.0%}} of quotes inside the spread. The paper found the first expiry to be the worst; here it {{results.real.claim.first_is_worst?is the worst too|is not the worst}}.
* Unconstrained SVI does better on this measure (median {{results.real.free_within_median:.0%}} inside the
  spread) and in RMSE ({{results.real.free_rmse_median:.2f}} against {{results.real.svi_rmse_median:.2f}} vol
  points), but it is also far from the bar. The price of removing arbitrage is visible; the larger problem is
  that a five-parameter smile cannot sit inside very tight modern SPX spreads (median half-spread {{results.real.half_spread_median:.2f}} vol points) across
  hundreds of strikes.

**Is it the weighting?** The paper minimises unweighted price differences, so deep out-of-the-money puts, which
have tiny prices, hardly count; that is where the fit misses most in vol terms (Figure 2). Rerunning the recipe
with each price error divided by that quote's own half-spread cuts the median RMSE to
{{results.real.spread_weighted.svi_rmse_median:.2f}} vol points, but the median share inside the spread falls to
{{results.real.spread_weighted.svi_within_median:.0%}} and {{results.real.spread_weighted.n_rest_failing}} of
{{results.real.spread_weighted.n_rest}} expiries still fail. The weighting moves the error around; it does not
remove it.

So on this data the claim does not hold under either weighting. What does hold is the paper's main point: the unconstrained fits are
better in RMSE but {{results.real.n_free_with_arbitrage}} of {{results.real.n_expiries}} of them imply a negative
density somewhere, and the recipe removes that at a cost of {{results.real.rmse_cost_median:.2f}} vol points of median RMSE.

**Arbitrage left in the final surface.**
* Butterfly: {{results.real.repairs.none}} expiries needed no repair, {{results.real.repairs.call_wing}} had the
  call wing repaired, {{results.real.repairs.put_wing}} the put wing, {{results.real.repairs.both_wings}} both.
  In {{results.real.repairs.unrepaired}} expiries a tiny negative g remains that the wing repair cannot remove;
  the worst is {{results.real.svi_min_g_worst:.4f}}.
* Calendar: inside the quoted strikes the largest amount by which a shorter expiry sits above a longer one is
  {{results.real.max_calendar_gap_quoted:.2e}} in total variance. Outside the quotes,
  {{results.real.n_crossed_full_line}} neighbouring pairs still cross; the paper handles that region by
  extrapolating with SSVI (Section 5.3), which this project does not implement.

**Overfitting check.** Refitting with every {{results.real.holdout.every}}th strike left out gives a holdout RMSE
of {{results.real.holdout.svi.holdout_rmse:.2f}} vol points against {{results.real.holdout.svi.in_sample_rmse:.2f}}
in sample, both pooled over all quotes ({{results.real.holdout.svi.n_holdout}} held out). Held-out error is no
worse than in-sample error, so five parameters per expiry are not overfitting.

## 5. Extension: does the ATM skew scale like 1/sqrt(T)?

Square-root SVI builds in an ATM volatility skew d sigma / dk = rho eta / (2 sqrt(T)), so the skew falls like
T^(-1/2). The fitted skew of each expiry is psi_t / sqrt(T) (psi_t in SVI-JW is the skew scaled by sqrt(T)).
Regressing log |d sigma / dk| on log T across
{{results.real.skew.n_expiries}} expiries (T >= {{config.extension.skew_min_years}} years) gives a slope of
**{{results.real.skew.slope:.3f}}**, with a {{config.extension.ci_level:.0%}} bootstrap interval of
[{{results.real.skew.ci_low:.3f}}, {{results.real.skew.ci_high:.3f}}], which
{{results.real.skew.sqrt_svi_inside_ci?includes|excludes}} the square-root value of -1/2. The points are not on one straight line either: the skew is flatter
than the fit at the shortest expiries and steeper at the longest, so a single power law is only a summary.

![Skew scaling](figures/fig5_skew_scaling.png)

## 6. Two checks from Gatheral's book (added in the recheck)

These came from *The Volatility Surface* (Gatheral, 2006) after the results above were known, so `config.yaml` marks
them as not pre-registered. Both read the stored fits and change no earlier number.

* Lee's moment formula (book pp.97-98, cited by the paper on p.1 and in Remark 4.3): total variance grows at most like
  {{targets.lee_moment_bound.max_wing_slope}} |k| in each wing. The arbitrage-free fits stay far inside it (steepest
  call wing {{results.real.lee.svi.max_right:.2f}}, put wing {{results.real.lee.svi.max_left:.2f}}). Of the
  unconstrained fits, {{results.real.lee.free.n_above}} of {{results.real.lee.free.n}} break it, up to
  {{results.real.lee.free.max_right:.2f}} on the call side.
* The book's Table 3.1 lists SPX ATM skews from an SVI fit on 15 September 2005. The same power-law fit gives
  {{results.real.book_skew.slope:.2f}} [{{results.real.book_skew.ci_low:.2f}}, {{results.real.book_skew.ci_high:.2f}}].
  Over the same maturities (one to 21 months) the 2026 chain gives {{results.real.skew_book_range.slope:.2f}}
  [{{results.real.skew_book_range.ci_low:.2f}}, {{results.real.skew_book_range.ci_high:.2f}}]. Both decay more
  slowly than -1/2; the 2005 skew falls a little faster and the two intervals only just fail to overlap.

## What matched and what did not

| Paper | This project |
|---|---|
| SVI-JW numbers, guaranteed wing, Remark 5.1 | Reproduced to all printed digits |
| Optimal wing c* | Not reproduced; our optimum is the arbitrage boundary, see Section 2 |
| Theorem 4.2, Lemma 4.2 | Hold in every random draw |
| Remark 4.4 | Holds only for gamma <= 1/2 |
| "Fit quality almost perfect" on SPX | Fails the pre-registered test on a 2026 SPX chain |
| Recipe removes arbitrage that free fits contain | Yes, at {{results.real.rmse_cost_median:.2f}} vol points of median RMSE |
| Lee's wing bound (check from Gatheral's book) | Arbitrage-free fits inside it; {{results.real.lee.free.n_above}} unconstrained fits break it |

## Changes after pre-registration

The design commit fixed the paper targets, tolerances and the claim threshold. These parts changed after the
first real-data run, all visible in git history:

1. Price residuals are divided by one constant per expiry (the median half-spread). The minimiser of the paper's
   unweighted objective is unchanged; without it the optimiser stopped at its start.
2. The arbitrage penalties became smooth (grid integrals of squared violations) and are applied by continuation
   over increasing weights. Hard constraints and max-type penalties stalled the solver.
3. The wing repair works on both wings (the put wing by mirroring k to -k).
4. The calendar penalty only covers the quoted strike range, as in the paper, which extrapolates beyond it.
5. The stale-quote filter was added after the first fit showed isolated quotes breaking convexity.
6. The skew extension first regressed psi_t itself on T. That was a definition error: psi_t is the skew times
   sqrt(T), so it was corrected to psi_t / sqrt(T) before the results were written up.

7. In the recheck of December 2026 I added the two checks of section 6 and a profile of the raw chain. They read the
   stored fits and change no earlier number.

The claim threshold ({{results.real.claim.threshold:.0%}}) did not change.

## What is in the repo

| Path | What it is |
|---|---|
| `notebooks/Gatheral_Jacquier_2014_Replication.ipynb` | the write-up: every step, with what it does, why and what came out |
| `config.yaml` | every setting; the claim threshold was fixed before the real-data run |
| `paper/targets.json` | numbers transcribed from the paper and from Gatheral's book, with pages |
| `src/svi/formulas.py` | raw, natural and SVI-JW parameters, g(k), SSVI, Theorem 4.2 conditions |
| `src/svi/replicate.py` | Examples 3.1 and 5.1, Remark 5.1, the Monte Carlo theorem checks |
| `src/svi/data.py` | SPX snapshot, parity forwards, rate line, implied vols, stale-quote filter |
| `src/svi/calibrate.py` | the Section 5.2 recipe with penalty continuation and the Section 5.1 repair |
| `src/svi/realdata.py` | fit metrics, arbitrage checks, claim test, holdout, skew scaling, the book checks |
| `src/svi/run_all.py` | runs everything and writes `reports/`, `figures/` and this README |
| `tools/render.py`, `tools/make_notebook.py`, `tools/make_card.py` | fill the README, the page, the notebook and the portfolio card from the results |
| `tests/` | formula tests, and checks that every document matches the results |
| `HISTORY.md`, `docs/proposal.md`, `MODEL_CARD.md` | research log, the plan, intended use |

## How to run it

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt   # Windows: .venv\Scripts\pip
PYTHONPATH=src python -m svi.run_all          # about 5 minutes; --refresh downloads a new chain
PYTHONPATH=src python -m pytest -q
```

No login is needed. `--refresh` replaces the stored chain and changes every real-data number.

## Data

* SPX options (Cboe) via Yahoo Finance, one snapshot stored in `data/` with its retrieval time in
  `data/spx_options_snapshot_meta.json` (retrieved {{results.snapshot.retrieved_utc}}).
* The paper's 2011 quotes were supplied privately to the authors and are not public.
* Gatheral (2006), Table 3.1, for the 2005 skew comparison, transcribed into `paper/targets.json`.
* The paper's PDF is not committed; it is free on arXiv.

## Limitations

* One snapshot on one day (Christmas Eve, a half session). The paper also used one snapshot, but results on a
  different day will differ.
* Yahoo quotes are delayed and not synchronised across strikes; the stale filter removes the worst cases only.
* The discount curve pools the parity rates of every expiry, so the noisy short expiries tilt it down at the long
  end and the longest forwards carry a small error. It was part of the pre-registered design and stays; the
  Longstaff & Schwartz project fits the curve to expiries of at least 0.2 years instead.
* The SSVI extrapolation of Section 5.3 is not implemented, so calendar arbitrage is controlled only within the
  quoted strikes. Butterfly arbitrage is checked on k in [{{config.replication.check_grid.min}},
  {{config.replication.check_grid.max}}], and small violations remain in some expiries (Section 4).
* Under either weighting, five parameters per expiry cannot follow both the deep put wing and the centre of the
  smile on this data.

See [MODEL_CARD.md](MODEL_CARD.md) for intended use.

## References

* Gatheral, J. and Jacquier, A. (2014). Arbitrage-free SVI volatility surfaces. *Quantitative Finance*, 14(1),
  59-71. [arXiv:1204.0646](https://arxiv.org/abs/1204.0646)
* Gatheral, J. (2006). *The Volatility Surface: A Practitioner's Guide*. Wiley.
* Lee, R. (2004). The moment formula for implied volatility at extreme strikes. *Mathematical Finance*, 14(3), 469-480.
