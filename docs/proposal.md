# Proposal: replicating Gatheral and Jacquier (2014) on real SPX quotes

Paper: Jim Gatheral and Antoine Jacquier, "Arbitrage-free SVI volatility surfaces", Quantitative Finance 14(1), 59-71, 2014 (arXiv:1204.0646, 27 pages in the arXiv version used here).

This is the plan behind the pre-registration commit of December 2026, made before any real data was fitted. I wrote it out as a separate file in the recheck of 30 December 2026, from that commit's config.yaml, targets and message; it adds nothing that the commit did not already fix.

## What the paper is about

SVI writes the total implied variance of one expiry as a five-parameter function of log-moneyness. Practitioners like it because it fits equity smiles well and its wings are straight lines, as Roger Lee's moment formula says they must be. Nothing in the formula stops the prices it implies from allowing arbitrage, though. The paper:

- gives an exact test for butterfly arbitrage in one smile, the function g(k) of equation (2.1), and an example smile (Example 3.1, from Axel Vogt) that fails it;
- introduces SSVI, a surface family with simple conditions that rule out calendar arbitrage (Theorem 4.1) and butterfly arbitrage (Theorem 4.2), and a power-law family claimed to be free of both (Remark 4.4);
- shows how to repair a bad smile while keeping its ATM variance, skew and put wing (Section 5.1, Example 5.1);
- calibrates to SPX quotes from 15 September 2011 with a recipe (Section 5.2) and reports that, apart from the first expiry, "the fit quality is almost perfect" (Section 5.4).

## Why I am rebuilding it

The August 2026 version in this repo was one script that ran on a synthetic option chain by default. It produced clean figures, but there was no real data in it, it did not follow the paper's steps or check any of the paper's numbers, and its write-up described results that came from a generator I wrote myself, so it replicated nothing.

## What I plan to do

1. Transcribe every number the paper prints in Examples 3.1 and 5.1 into paper/targets.json with its page.
2. Rebuild the formulas: raw, natural and SVI-JW parameterisations and the conversions between them, g(k), the density, SSVI and the Theorem 4.2 conditions.
3. Reproduce Example 3.1 (g < 0 for the Vogt smile) and Example 5.1 (its SVI-JW numbers, the guaranteed repair and the "optimal" repair) to the printed digits.
4. Test Theorem 4.2, Lemma 4.2 and Remark 4.4 on thousands of random SSVI surfaces. A theorem cannot be proved by examples, but one counterexample refutes it.
5. Download a full SPX chain with bids and asks, keep it in data/ so every run uses the same file, and prepare it: settlement roots, discount factors and forwards from put-call parity, out-of-the-money quotes, Black-76 implied vols at bid, mid and ask.
6. Run the Section 5.2 recipe: square-root SVI on all expiries as the start, then raw SVI expiry by expiry under large penalties for butterfly and calendar arbitrage, then the Section 5.1 repair for anything left. Fit every expiry without penalties as the baseline.
7. Test the "almost perfect" claim with a rule fixed now: the fitted vol must lie inside the bid-ask range for at least 90% of quotes in every expiry after the first.
8. Check overfitting by refitting with every fifth strike held out.
9. Extension: square-root SVI assumes the ATM skew falls like T^(-1/2). Fit the power on the calibrated expiries, with a bootstrap interval.

Pseudo code for the calibration:

```
quotes  = SPX chain -> OTM calls and puts, parity forwards, Black-76 vols
theta_t = ATM total variance per expiry, made increasing in t
(rho, eta) = fit square-root SSVI to all expiries               # Section 5.2, step 1
for each expiry, shortest first:
    start from the SSVI smile of that expiry
    for weight in increasing penalty path:
        minimise sum (model price - mid price)^2
                 + weight * (butterfly violation of g(k) < 0)
                 + weight * (calendar violation against the previous expiry)
    if g(k) < 0 anywhere: apply the Section 5.1 wing repair         # Section 5.1
score: share of quotes with the fitted vol inside [bid vol, ask vol]
```

## Problems I expect

- The paper's 2011 quotes are private, so the real-data part cannot match its numbers; it can only test whether its claims hold on the same market today.
- The paper does not state the strike grid or weights behind the "optimal" repair in Example 5.1, so that number may not reproduce exactly.
- Yahoo Finance quotes are delayed and not synchronised across strikes, so some will be stale.
- Today's SPX spreads are much tighter than in 2011, which makes "inside the bid-ask range" a hard bar.

## Out of scope

- The SSVI extrapolation beyond the quoted strikes in Section 5.3.
- Several snapshots or days. The paper uses one day and so does this replication.
