# Research log

I kept this log while working on the replication. Each entry matches one commit, so the commit history and this file tell the same story.

## 1. Starting point (August 2026)

The first version of this repo was one script, Arbitrage_Free_Volatility_Surface_SVI_SSVI.py, with a Word report and plain-English notes. It fitted raw SVI per expiry and SSVI across expiries and drew arbitrage diagnostics, but by default it ran on a synthetic option chain from its own generator, with "calm" and "stressed" presets. Nothing in it was checked against the paper, and the report's numbers came from data I had made up. It now sits in _archive_old_version/, which stays local.

## 2. Pre-registration

Before fitting any real data I rewrote the project as a replication of Gatheral and Jacquier (2014) and committed the design on its own: config.yaml with the data filters, the Section 5.2 recipe, the tolerance for the paper's printed numbers (7 significant digits), the skew extension, and the reading of the "almost perfect" claim (the fitted vol inside the bid-ask range for at least 90% of quotes in every expiry after the first). paper/targets.json holds the paper's numbers with their pages. The plan is in docs/proposal.md.

## 3. The full run

The closed-form part came back exactly: the SVI-JW numbers of the Vogt smile, the guaranteed wing and Remark 5.1 match to every printed digit (7 of 7). The one printed number that did not was the "optimal" repaired wing, c* = 0.8565. With ṽ fixed, moving c away from the original smile only adds price error, so the optimum should be where the arbitrage just disappears. That point is at c = 0.9218, 7.6% away, and a direct penalised search lands there too. The paper's c* is strictly inside the arbitrage-free region and fits prices 29% worse, so I think the paper used a different objective that it does not state.

Theorem 4.2 held on all 5,000 random surfaces and Lemma 4.2 on every surface pushed past its first condition. Remark 4.4 did not hold as written: with γ > 1/2, 205 of 300 random surfaces from the paper's power-law family have a negative density at short expiries. The paper's own calibration uses γ = 1/2, which is safe.

On a real SPX chain from 24 December 2026 (46 expiries, 5,888 quotes after filtering), the recipe removed the butterfly arbitrage that all 46 unconstrained fits contained, at a cost of 1.00 vol point of median RMSE. The "almost perfect" claim failed my pre-registered test in all 45 expiries after the first. Weighting each price error by its quote's half-spread lowered the RMSE but still failed every expiry. The skew extension gave a power of -0.33, well away from square-root SVI's -1/2.

Several parts of the code changed after the first real-data run, before I wrote anything up. Each is listed under "Changes after pre-registration" in the README: residual scaling per expiry, smooth penalties applied by continuation, the wing repair for the put wing, the calendar penalty limited to the quoted strikes, the stale-quote filter, and the skew definition. The claim threshold did not change.

## 4. The notebook rewrite

The first notebook was mostly code and output. I rewrote it so that each step says what it does, why and what the result means, with the fast parts computed live (the Vogt smile, SVI-JW, both repairs, one SSVI surface per theorem and the whole SPX data preparation, which it checks against the stored panel). Its text is rendered from reports/results.json like the README, and a test fails if it falls out of date. Writing it made me look at the rate line properly: pooling every expiry lets the noisy short end tilt the line down at the long end. That was part of the pre-registered design, so it stays, and the Longstaff and Schwartz project fits its curve to expiries of at least 0.2 years instead.

## 5. Recheck against the portfolio standard (30 December 2026)

I went back over the repo with the same checklist I now use for every project and found four gaps: no research log (this file), no proposal, no portfolio card, and a notebook without the standard parts (a title that asks the question, the paper in one page with pseudo code, a data profile, a full re-evaluation and a wrap up). The proposal in docs/proposal.md is reconstructed from the pre-registration commit and its config.yaml, not written fresh; everything it lists is in that commit.

I also read the SVI chapter and the asymptotics chapter of Gatheral's book The Volatility Surface (2006) and added two checks from it. They came after the results, so config.yaml marks them as not pre-registered:

- Lee's moment formula says total variance can grow at most like 2|k| in each wing. The arbitrage-free fits stay far inside it (steepest wing 0.28), but 6 of the 46 unconstrained fits break it, with a call-wing slope as high as 3.40. That is a second kind of arbitrage the unconstrained fits carry, beyond the negative densities already counted.
- Table 3.1 of the book lists SPX ATM skews from an SVI fit on 15 September 2005. The same power-law fit on it gives -0.43, and on the 2026 expiries over the same range (one month to 21 months) -0.38. Both decay more slowly than -1/2, so the 2026 result is not a quirk of one chain. The 2005 decay is the steeper one: the two 95% intervals come within 0.002 of each other without overlapping.

None of the earlier numbers changed: the new checks read the fits from the cache of the full run.

## References

* Gatheral, J. and Jacquier, A. (2014). Arbitrage-free SVI volatility surfaces. *Quantitative Finance*, 14(1), 59-71.
* Gatheral, J. (2006). *The Volatility Surface: A Practitioner's Guide*. Wiley.
