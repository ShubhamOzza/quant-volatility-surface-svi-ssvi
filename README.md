# Can SVI fit a real option smile without allowing arbitrage?

<!-- README.md is generated from README.template.md by tools/render.py. Edit the template, not README.md. -->

A replication of Gatheral and Jacquier (2014), "Arbitrage-free SVI volatility surfaces" (*Quantitative Finance*
14(1), [arXiv:1204.0646](https://arxiv.org/abs/1204.0646)), done for my MS FinTech portfolio at UT Dallas.

The paper shows how to test an SVI smile for arbitrage, gives a surface family (SSVI) with conditions that rule it
out, repairs a bad smile, and says that on SPX options its calibration recipe fits "almost perfectly" after the first
expiry. I rebuilt it from the formulas up, reproduced its printed examples, tested its theorems on
5000 random surfaces and ran its recipe on a real SPX chain (46
expiries, 5888 quotes from 2026-12-24). I added a pre-registered test of the
fit claim, an unconstrained baseline, a holdout refit, a test of how the skew falls with maturity, and two checks from
Gatheral's book *The Volatility Surface*.

Start with the notebook: [`notebooks/Gatheral_Jacquier_2014_Replication.ipynb`](notebooks/Gatheral_Jacquier_2014_Replication.ipynb).
It explains every step. Every number here and there is read from `reports/results.json`, and the tests fail if either
falls out of date. Project page: https://shubhamozza.github.io/quant-volatility-surface-svi-ssvi/

## Results in one table

| | |
|---|---|
| Closed-form numbers from the paper reproduced (7 significant digits) | **7 of 7** |
| Paper's "optimal" repaired wing c* | **not reproduced**: ours 0.92175 vs paper 0.8565 (7.6% apart) |
| Theorem 4.2 on 5000 random SSVI surfaces | 0 violations |
| Remark 4.4 (power-law SSVI is arbitrage-free) | holds for gamma <= 1/2; for gamma > 1/2, 205 of 300 draws have butterfly arbitrage |
| Real data | SPX, 46 expiries, 5888 quotes, snapshot 2026-12-24 |
| Arbitrage-free SVI fit, median RMSE per expiry | 1.24 vol points (unconstrained SVI: 0.24) |
| Unconstrained SVI fits with butterfly arbitrage | **46 of 46** |
| Paper's claim "fit quality almost perfect after the first expiry" (pre-registered test) | **fails**: 45 of 45 expiries below the 90% bar |
| Lee's bound of 2 on the wing slopes (added in the recheck) | arbitrage-free fits: 0 of 46 above; unconstrained: 6 of 46 |
| ATM skew power (square-root SVI assumes -0.5) | 2026: -0.33; Gatheral's 2005 SPX table: -0.43 |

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

| Result | Quantity | Paper | Ours | Rel. gap | Tolerance | Match |
|---|---|---|---|---|---|---|
| Example 5.1 JW | v | 0.01742625 | 0.01742625 | 1.5e-07 | 2e-06 | yes |
| Example 5.1 JW | psi | -0.1752111 | -0.1752111 | 2.3e-07 | 2e-06 | yes |
| Example 5.1 JW | p | 0.6997381 | 0.6997381 | 5.9e-09 | 2e-06 | yes |
| Example 5.1 JW | c | 1.316798 | 1.316798 | 1.7e-07 | 2e-06 | yes |
| Example 5.1 JW | v_tilde | 0.0116249 | 0.0116249 | 2.8e-07 | 2e-06 | yes |
| Guaranteed wing (5.1) | c' | 0.3493158 | 0.3493158 | 6.4e-08 | 2e-06 | yes |
| Guaranteed wing (5.1) | v_tilde' | 0.01548182 | 0.01548182 | 3.1e-07 | 2e-06 | yes |
| Optimal wing | c* | 0.8564763 | 0.9217545 | 7.6e-02 | 1e-02 | **no** |
| Optimal wing | v_tilde* | 0.0116249 | 0.0116249 | 2.8e-07 | 1e-02 | yes |

* The Vogt smile's g is negative for k in [0.6425,
  1.2565], lowest -0.032864 at
  k = 0.8795 (Figure 1). The guaranteed repair lifts the minimum of g to
  0.2535.
* Remark 5.1: v(1 - rho^2) = 0.015795 against
  v_tilde = 0.011625, so the condition
  fails for the Vogt smile, as the paper says.

![Vogt smile and its repairs](figures/fig1_vogt_repair.png)

### The one printed number that does not reproduce

The paper's "optimal" repair keeps v_tilde and picks the call wing c by least squares on option prices plus a
large butterfly penalty. With v_tilde fixed, moving c away from the original smile only increases the price
error, so the optimum is the smallest move that removes the arbitrage: the point where min g reaches zero.
That boundary is at c = 0.92175. A direct penalised Nelder-Mead search over
(c, v_tilde) lands at the same place: c = 0.92175.

The paper's c* = 0.8565 lies strictly inside the arbitrage-free region (its min g is
0.0081, not zero) and its price error is
29.0% larger than the boundary's. The paper does not state the strike
grid or weights of its objective, so a different objective could explain the gap. Its v_tilde* matches because
it equals the original v_tilde.

## 3. The theorems, tested numerically

| Statement | Test | Result | Holds |
|---|---|---|---|
| Theorem 4.2 (sufficient for no butterfly arbitrage) | 5000 random SSVI surfaces inside the conditions | 0 with g < 0 (smallest g 0.0242) | yes |
| Lemma 4.2 (condition 1 is necessary) | same 5000 draws pushed past condition 1 | 100.0% show g < 0 | yes |
| Remark 4.4, phi from (4.5), gamma <= 1/2 | 300 random (rho, eta, gamma) with eta(1+|rho|) <= 2 | 0 calendar, 0 fail Theorem 4.2, 0 with real g < 0 | yes |
| Remark 4.4, phi from (4.5), gamma > 1/2 | 300 random (rho, eta, gamma) with eta(1+|rho|) <= 2 | 0 calendar, 241 fail Theorem 4.2, 205 with real g < 0 | **no** |

Remark 4.4 says that phi(theta) = eta / (theta^gamma (1 + theta)^(1 - gamma)) with eta (1 + |rho|) <= 2 gives a
surface free of static arbitrage. The calendar half holds in every draw. The butterfly half needs gamma <= 1/2:
with gamma > 1/2, theta phi(theta)^2 grows without bound as theta goes to 0, so Theorem 4.2's second condition
fails at short expiries and the density does go negative. The paper's own example in Section 5.3 uses
gamma = 1/2, which is safe.

## 4. Real data: an SPX option chain

**Data.** The paper used 3pm SPX quotes from 15 September 2011 supplied privately; they are not public. This
project uses the same kind of data, a full SPX chain with bids and asks, downloaded from Yahoo Finance and stored
in `data/` (last trade 2026-12-24T18:14:59+00:00, spot 7430.93). Each run
re-reads that file, so the numbers are reproducible; `--refresh` downloads a new chain.

**Preparation** (all settings in `config.yaml`):
* PM-settled SPXW contracts where listed, AM-settled SPX otherwise; time to expiry to the settlement time.
* Discount factors from a Huber regression line through the put-call-parity rates of all expiries:
  r(T) = 0.0586 + (-0.0159) T. Forwards from parity
  with that discount factor.
* Out-of-the-money quotes only, Black-76 implied vols at bid, mid and ask.
* 629 stale quotes removed because their prices broke monotonicity or convexity
  in strike by more than one half-spread (a model-free test).

This leaves 46 expiries from T = 0.0113 to
1.978 years (2026-12-28 to 2028-12-15).

**Calibration**, following Section 5.2: square-root SVI (rho = -0.576,
eta = 1.162) on all expiries as the start; then raw SVI expiry by expiry, shortest
first, minimising squared price errors plus penalties for g < 0 and for falling below the previous expiry. The
paper's recipe names only the calendar penalty (its Definition 5.1 crossedness); the butterfly penalty and the final
repair are mine, because Section 5.3 takes the fitted smiles to be free of butterfly arbitrage.
Penalty weights rise from 1e+02 to 1e+10,
each solve starting from the last. Any butterfly violation left over is removed with the paper's own Section 5.1
wing repair.

| Measure | Arbitrage-free SVI (paper weighting) | Arbitrage-free SVI (spread weighting) | Unconstrained SVI | Unit |
|---|---|---|---|---|
| Median RMSE across expiries | 1.24 | 0.65 | 0.24 | vol points |
| Median share of quotes inside bid-ask | 27 | 19 | 38 | % |
| Expiries with butterfly arbitrage (min g < 0) | 24 / 46 | 25 / 46 | 46 / 46 | count |
| Holdout RMSE (every n-th strike left out) | 1.44 | n/a | n/a | vol points |

![SPX smiles](figures/fig2_spx_slices.png)

![Total variance surface](figures/fig3_total_variance.png)

![Fit quality](figures/fig4_fit_quality.png)

<details><summary>Every expiry</summary>

| Expiry | T (years) | Quotes | ATM vol | SVI RMSE | Unconstrained RMSE | Half-spread | Inside spread | min g | Repair |
|---|---|---|---|---|---|---|---|---|---|
| 2026-12-28 | 0.011 | 64 | 5.5% | 0.54 | 0.31 | 0.51 | 86% | -3.8e-03 | unrepaired |
| 2026-12-29 | 0.014 | 92 | 7.2% | 1.36 | 0.31 | 0.39 | 35% | -1.8e-03 | unrepaired |
| 2026-12-30 | 0.017 | 87 | 8.0% | 0.27 | 0.24 | 0.37 | 80% | 0.0e+00 | call_wing |
| 2026-12-31 | 0.019 | 271 | 9.2% | 0.71 | 0.31 | 0.50 | 51% | 1.0e-16 | call_wing |
| 2027-01-04 | 0.030 | 76 | 8.7% | 0.35 | 0.17 | 0.11 | 70% | -3.6e-05 | unrepaired |
| 2027-01-05 | 0.033 | 93 | 9.2% | 0.45 | 0.15 | 0.12 | 61% | -3.3e-04 | unrepaired |
| 2027-01-06 | 0.036 | 76 | 9.6% | 0.73 | 0.19 | 0.14 | 45% | -4.4e-06 | unrepaired |
| 2027-01-07 | 0.039 | 72 | 9.8% | 0.55 | 0.16 | 0.13 | 54% | -5.8e-04 | unrepaired |
| 2027-01-08 | 0.041 | 143 | 10.3% | 0.72 | 0.24 | 0.11 | 50% | -4.7e-04 | unrepaired |
| 2027-01-11 | 0.050 | 67 | 10.2% | 1.05 | 0.24 | 0.10 | 33% | -8.1e-06 | unrepaired |
| 2027-01-12 | 0.052 | 74 | 10.4% | 1.22 | 0.26 | 0.09 | 32% | -1.2e-04 | unrepaired |
| 2027-01-13 | 0.055 | 65 | 10.9% | 0.99 | 0.16 | 0.10 | 38% | -2.5e-04 | unrepaired |
| 2027-01-14 | 0.058 | 57 | 11.1% | 1.65 | 0.28 | 0.09 | 42% | -1.3e-04 | unrepaired |
| 2027-01-15 | 0.061 | 147 | 11.3% | 1.10 | 0.25 | 0.12 | 28% | -1.9e-05 | unrepaired |
| 2027-01-19 | 0.072 | 61 | 11.0% | 1.33 | 0.19 | 0.07 | 33% | -6.2e-05 | unrepaired |
| 2027-01-20 | 0.074 | 40 | 11.1% | 2.65 | 0.34 | 0.12 | 20% | -3.2e-04 | unrepaired |
| 2027-01-21 | 0.077 | 48 | 11.3% | 1.76 | 0.15 | 0.10 | 35% | -2.5e-04 | unrepaired |
| 2027-01-22 | 0.080 | 131 | 11.4% | 1.26 | 0.21 | 0.08 | 26% | -1.2e-04 | unrepaired |
| 2027-01-25 | 0.088 | 41 | 11.4% | 3.70 | 0.42 | 0.09 | 12% | -1.1e-05 | unrepaired |
| 2027-01-26 | 0.091 | 26 | 11.5% | 1.95 | 0.15 | 0.09 | 27% | -4.5e-05 | unrepaired |
| 2027-01-29 | 0.099 | 380 | 12.3% | 1.63 | 0.24 | 0.08 | 30% | 3.5e-17 | call_wing |
| 2027-02-01 | 0.107 | 40 | 12.2% | 4.13 | 0.20 | 0.09 | 18% | 2.2e-15 | both_wings |
| 2027-02-05 | 0.118 | 106 | 12.7% | 3.28 | 0.25 | 0.07 | 19% | -3.6e-06 | unrepaired |
| 2027-02-12 | 0.137 | 76 | 13.0% | 2.68 | 0.18 | 0.07 | 20% | -3.4e-06 | unrepaired |
| 2027-02-17 | 0.150 | 15 | 12.9% | 0.93 | 0.16 | 0.13 | 53% | -7.1e-05 | unrepaired |
| 2027-02-19 | 0.156 | 112 | 13.1% | 1.31 | 0.26 | 0.05 | 22% | -1.1e-05 | unrepaired |
| 2027-02-26 | 0.176 | 316 | 13.3% | 1.39 | 0.26 | 0.05 | 26% | 5.6e-17 | put_wing |
| 2027-03-05 | 0.195 | 75 | 13.6% | 2.47 | 0.23 | 0.05 | 25% | 1.9e-16 | call_wing |
| 2027-03-19 | 0.233 | 98 | 14.1% | 2.09 | 0.26 | 0.04 | 16% | 2.2e-02 | none |
| 2027-03-31 | 0.266 | 282 | 14.2% | 1.44 | 0.32 | 0.05 | 17% | 6.9e-17 | put_wing |
| 2027-04-16 | 0.310 | 50 | 14.6% | 1.62 | 0.29 | 0.05 | 12% | 1.6e-16 | put_wing |
| 2027-04-30 | 0.348 | 175 | 15.0% | 1.05 | 0.22 | 0.04 | 25% | 4.9e-17 | call_wing |
| 2027-05-28 | 0.425 | 116 | 15.5% | 1.22 | 0.19 | 0.04 | 15% | 3.6e-16 | put_wing |
| 2027-06-17 | 0.479 | 204 | 15.7% | 2.42 | 0.28 | 0.06 | 19% | 9.7e-17 | call_wing |
| 2027-06-30 | 0.515 | 309 | 15.8% | 0.63 | 0.22 | 0.03 | 13% | 1.0e-16 | call_wing |
| 2027-07-16 | 0.558 | 182 | 16.0% | 2.38 | 0.31 | 0.06 | 20% | 2.0e-16 | put_wing |
| 2027-08-20 | 0.654 | 179 | 16.2% | 1.93 | 0.34 | 0.05 | 19% | -4.5e-05 | unrepaired |
| 2027-09-17 | 0.731 | 185 | 15.4% | 2.11 | 0.24 | 0.05 | 14% | 6.9e-18 | call_wing |
| 2027-09-30 | 0.767 | 142 | 15.0% | 0.64 | 0.46 | 0.04 | 4% | 2.3e-01 | none |
| 2027-10-15 | 0.808 | 180 | 16.8% | 1.19 | 0.32 | 0.05 | 22% | 1.1e-16 | put_wing |
| 2027-11-19 | 0.904 | 198 | 17.0% | 1.08 | 0.29 | 0.05 | 34% | 2.1e-17 | put_wing |
| 2027-12-17 | 0.980 | 179 | 17.0% | 1.51 | 0.20 | 0.05 | 21% | -1.4e-05 | unrepaired |
| 2028-01-21 | 1.076 | 172 | 17.1% | 0.86 | 0.23 | 0.06 | 32% | 3.2e-16 | put_wing |
| 2028-03-17 | 1.230 | 91 | 17.3% | 0.37 | 0.17 | 0.06 | 59% | 3.3e-16 | put_wing |
| 2028-06-16 | 1.479 | 179 | 17.2% | 0.38 | 0.20 | 0.08 | 56% | 6.9e-18 | put_wing |
| 2028-12-15 | 1.978 | 116 | 17.1% | 0.68 | 0.23 | 0.11 | 51% | 2.5e-16 | put_wing |

RMSE and half-spread in vol points. min g is the smallest value of g(k) on the check grid; negative means a negative density.

</details>

### Was the fit "almost perfect"?

The test was fixed before the real data was fitted (commit "Pre-register the Gatheral & Jacquier (2014)
replication design"): the fitted vol must lie inside the bid-ask range for at least
90% of quotes in every expiry except the first.

* Expiries after the first that fail: **45 of 45**.
  In 36 of 46 expiries the median error is larger than
  the median half-spread.
  Median share inside the spread: 27%.
* The first expiry has 86% of quotes inside the spread. The paper found the first expiry to be the worst; here it is not the worst.
* Unconstrained SVI does better on this measure (median 38% inside the
  spread) and in RMSE (0.24 against 1.24 vol
  points), but it is also far from the bar. The price of removing arbitrage is visible; the larger problem is
  that a five-parameter smile cannot sit inside very tight modern SPX spreads (median half-spread 0.08 vol points) across
  hundreds of strikes.

**Is it the weighting?** The paper minimises unweighted price differences, so deep out-of-the-money puts, which
have tiny prices, hardly count; that is where the fit misses most in vol terms (Figure 2). Rerunning the recipe
with each price error divided by that quote's own half-spread cuts the median RMSE to
0.65 vol points, but the median share inside the spread falls to
19% and 45 of
45 expiries still fail. The weighting moves the error around; it does not
remove it.

So on this data the claim does not hold under either weighting. What does hold is the paper's main point: the unconstrained fits are
better in RMSE but 46 of 46 of them imply a negative
density somewhere, and the recipe removes that at a cost of 1.00 vol points of median RMSE.

**Arbitrage left in the final surface.**
* Butterfly: 2 expiries needed no repair, 8 had the
  call wing repaired, 11 the put wing, 1 both.
  In 24 expiries a tiny negative g remains that the wing repair cannot remove;
  the worst is -0.0038.
* Calendar: inside the quoted strikes the largest amount by which a shorter expiry sits above a longer one is
  9.98e-04 in total variance. Outside the quotes,
  35 neighbouring pairs still cross; the paper handles that region by
  extrapolating with SSVI (Section 5.3), which this project does not implement.

**Overfitting check.** Refitting with every 5th strike left out gives a holdout RMSE
of 1.44 vol points against 1.54
in sample, both pooled over all quotes (1174 held out). Held-out error is no
worse than in-sample error, so five parameters per expiry are not overfitting.

## 5. Extension: does the ATM skew scale like 1/sqrt(T)?

Square-root SVI builds in an ATM volatility skew d sigma / dk = rho eta / (2 sqrt(T)), so the skew falls like
T^(-1/2). The fitted skew of each expiry is psi_t / sqrt(T) (psi_t in SVI-JW is the skew scaled by sqrt(T)).
Regressing log |d sigma / dk| on log T across
42 expiries (T >= 0.02 years) gives a slope of
**-0.328**, with a 95% bootstrap interval of
[-0.360, -0.293], which
excludes the square-root value of -1/2. The points are not on one straight line either: the skew is flatter
than the fit at the shortest expiries and steeper at the longest, so a single power law is only a summary.

![Skew scaling](figures/fig5_skew_scaling.png)

## 6. Two checks from Gatheral's book (added in the recheck)

These came from *The Volatility Surface* (Gatheral, 2006) after the results above were known, so `config.yaml` marks
them as not pre-registered. Both read the stored fits and change no earlier number.

* Lee's moment formula (book pp.97-98, cited by the paper on p.1 and in Remark 4.3): total variance grows at most like
  2 |k| in each wing. The arbitrage-free fits stay far inside it (steepest
  call wing 0.25, put wing 0.28). Of the
  unconstrained fits, 6 of 46 break it, up to
  3.40 on the call side.
* The book's Table 3.1 lists SPX ATM skews from an SVI fit on 15 September 2005. The same power-law fit gives
  -0.43 [-0.45, -0.41].
  Over the same maturities (one to 21 months) the 2026 chain gives -0.38
  [-0.41, -0.34]. Both decay more
  slowly than -1/2; the 2005 skew falls a little faster and the two intervals only just fail to overlap.

## What matched and what did not

| Paper | This project |
|---|---|
| SVI-JW numbers, guaranteed wing, Remark 5.1 | Reproduced to all printed digits |
| Optimal wing c* | Not reproduced; our optimum is the arbitrage boundary, see Section 2 |
| Theorem 4.2, Lemma 4.2 | Hold in every random draw |
| Remark 4.4 | Holds only for gamma <= 1/2 |
| "Fit quality almost perfect" on SPX | Fails the pre-registered test on a 2026 SPX chain |
| Recipe removes arbitrage that free fits contain | Yes, at 1.00 vol points of median RMSE |
| Lee's wing bound (check from Gatheral's book) | Arbitrage-free fits inside it; 6 unconstrained fits break it |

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

The claim threshold (90%) did not change.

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
  `data/spx_options_snapshot_meta.json` (retrieved 2026-12-27T07:25:22+00:00).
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
  quoted strikes. Butterfly arbitrage is checked on k in [-10,
  10], and small violations remain in some expiries (Section 4).
* Under either weighting, five parameters per expiry cannot follow both the deep put wing and the centre of the
  smile on this data.

See [MODEL_CARD.md](MODEL_CARD.md) for intended use.

## References

* Gatheral, J. and Jacquier, A. (2014). Arbitrage-free SVI volatility surfaces. *Quantitative Finance*, 14(1),
  59-71. [arXiv:1204.0646](https://arxiv.org/abs/1204.0646)
* Gatheral, J. (2006). *The Volatility Surface: A Practitioner's Guide*. Wiley.
* Lee, R. (2004). The moment formula for implied volatility at extreme strikes. *Mathematical Finance*, 14(3), 469-480.
