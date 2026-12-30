# Model card: arbitrage-free SVI surface calibration

This card describes the calibration in this repository, what it was tested on, and where it should not be trusted.
The numbers behind each statement are in `README.md` and the notebook.

## What it is

A calibration of the SVI implied-volatility parameterisation to a listed option chain, following Section 5.2 of
Gatheral & Jacquier (2014): square-root SVI on all expiries as the starting point, then one raw SVI smile per
expiry fitted to mid prices with large penalties for butterfly arbitrage (g(k) < 0) and calendar arbitrage
(a shorter expiry above a longer one), then the paper's Section 5.1 wing repair for any butterfly violation left.
The paper's recipe names only the calendar penalty; the butterfly penalty and the repair step are added here.

## Intended use

* Teaching and research: seeing what the paper's conditions do on real quotes.
* A starting point for building a production surface; it is not one.

## Not intended for

* Pricing or hedging real positions. The data are delayed Yahoo Finance quotes from one session.
* Extrapolation far beyond the quoted strikes. The paper's SSVI extrapolation (Section 5.3) is not implemented.

## Data

SPX options (Cboe, via Yahoo Finance), one snapshot stored in `data/` with its retrieval time in
`data/spx_options_snapshot_meta.json`. Out-of-the-money quotes with bid >= the configured minimum, relative
spread below the configured maximum, and no breach of monotonicity / convexity in strike beyond one half-spread.

## Evaluation

All figures are in `README.md`, generated from `reports/results.json`:
fit RMSE in implied-vol points per expiry, share of quotes where the fit lies inside the bid-ask range,
remaining butterfly / calendar violations, and a holdout refit with every n-th strike removed.
The test of the paper's fit claim was fixed in `config.yaml` before the real data were fitted. Two later checks,
added in the recheck and marked as such in `config.yaml`, compare every fitted wing slope with Lee's moment-formula
bound and the skew term structure with Gatheral's 2005 SPX table.

## Known limitations

* Five parameters per expiry cannot stay inside today's tight SPX spreads across several hundred strikes; the
  paper's "almost perfect" fit is not reached on this data.
* A few expiries keep a very small negative g that the wing repair cannot remove; see the README.
* Results depend on the snapshot. A different day will give different numbers.
* Discount factors come from a straight-line fit to the put-call-parity rates of every expiry rather than from an OIS
  curve, and the noisy short expiries tilt that line down at the long end.

## References

* Gatheral, J. and Jacquier, A. (2014). Arbitrage-free SVI volatility surfaces. *Quantitative Finance*, 14(1), 59-71.
* Gatheral, J. (2006). *The Volatility Surface: A Practitioner's Guide*. Wiley.
* Lee, R. (2004). The moment formula for implied volatility at extreme strikes. *Mathematical Finance*, 14(3), 469-480.
