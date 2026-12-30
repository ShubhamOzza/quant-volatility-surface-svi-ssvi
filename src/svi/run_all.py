"""One command for every number in the report.

    python -m svi.run_all            use the stored snapshot in data/
    python -m svi.run_all --refresh  download a new SPX chain first (changes every real-data number)

Writes reports/results.json, reports/per_expiry.csv, reports/iv_panel.csv, figures/*.png, then renders
README.md and docs/index.html from their templates.
"""
from __future__ import annotations

import argparse
import json
import pickle
import shutil
import subprocess
import sys
import time
from collections import Counter

import numpy as np
import pandas as pd

from . import figures
from .calibrate import calibrate
from .config import ROOT, load_config, load_targets, path
from .data import build_panel, download_snapshot, load_snapshot
from .realdata import (book_skew_scaling, claim_test, evaluate, holdout_check, lee_check, skew_on_range,
                       skew_scaling, snapshot_profile)
from .replicate import example_results, rel_gap, theorem_checks


def _clean(x):
    """JSON-safe copy: numpy scalars to Python, NaN to None."""
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [_clean(v) for v in x]
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    return x


def replication_table(rep: dict, targets: dict, cfg: dict) -> tuple[dict, dict]:
    """Paper value vs ours for every number the paper prints in Examples 3.1 / 5.1."""
    tol_x, tol_o = cfg["replication"]["tolerance_exact_rel"], cfg["replication"]["tolerance_optimal_rel"]
    rows, verdicts = [], {}
    items = [("Example 5.1 JW", "v", targets["example51_jw"]["v"], rep["jw"]["v"], tol_x),
             ("Example 5.1 JW", "psi", targets["example51_jw"]["psi"], rep["jw"]["psi"], tol_x),
             ("Example 5.1 JW", "p", targets["example51_jw"]["p"], rep["jw"]["p"], tol_x),
             ("Example 5.1 JW", "c", targets["example51_jw"]["c"], rep["jw"]["c"], tol_x),
             ("Example 5.1 JW", "v_tilde", targets["example51_jw"]["v_tilde"], rep["jw"]["v_tilde"], tol_x),
             ("Guaranteed wing (5.1)", "c'", targets["example51_guaranteed"]["c"], rep["guaranteed"]["c"], tol_x),
             ("Guaranteed wing (5.1)", "v_tilde'", targets["example51_guaranteed"]["v_tilde"],
              rep["guaranteed"]["v_tilde"], tol_x),
             ("Optimal wing", "c*", targets["example51_optimal"]["c"], rep["optimal_boundary"]["c"], tol_o),
             ("Optimal wing", "v_tilde*", targets["example51_optimal"]["v_tilde"], rep["optimal_boundary"]["v_tilde"],
              tol_o)]
    for block, name, paper, ours, tol in items:
        gap = rel_gap(ours, paper)
        ok = bool(gap <= tol)
        verdicts[f"{block} {name}"] = ok
        rows.append({"Result": block, "Quantity": name, "Paper": f"{paper:.7g}", "Ours": f"{ours:.7g}",
                     "Rel. gap": f"{gap:.1e}", "Tolerance": f"{tol:.0e}", "Match": "yes" if ok else "**no**"})
    return {"columns": ["Result", "Quantity", "Paper", "Ours", "Rel. gap", "Tolerance", "Match"], "rows": rows}, verdicts


def theorem_table(th: dict) -> dict:
    r44 = th["remark44"]
    rows = [{"Statement": "Theorem 4.2 (sufficient for no butterfly arbitrage)",
             "Test": f"{th['n_draws']} random SSVI surfaces inside the conditions",
             "Result": f"{th['theorem42_violations']} with g < 0 (smallest g {th['theorem42_min_g']:.4f})",
             "Holds": "yes" if th["theorem42_violations"] == 0 else "**no**"},
            {"Statement": "Lemma 4.2 (condition 1 is necessary)",
             "Test": f"same {th['n_draws']} draws pushed past condition 1",
             "Result": f"{100 * th['lemma42_share_negative']:.1f}% show g < 0",
             "Holds": "yes" if th["lemma42_share_negative"] == 1 else "**no**"}]
    for label, name in (("gamma_le_half", "gamma <= 1/2"), ("gamma_gt_half", "gamma > 1/2")):
        r = r44[label]
        rows.append({"Statement": f"Remark 4.4, phi from (4.5), {name}",
                     "Test": f"{r['draws']} random (rho, eta, gamma) with eta(1+|rho|) <= 2",
                     "Result": (f"{r['calendar_violations']} calendar, {r['sufficient_condition_failures']} fail "
                                f"Theorem 4.2, {r['actual_butterfly_arbitrage']} with real g < 0"),
                     "Holds": "yes" if r["calendar_violations"] == 0 and r["actual_butterfly_arbitrage"] == 0
                     else "**no**"})
    return {"columns": ["Statement", "Test", "Result", "Holds"], "rows": rows}


def expiry_table(per: pd.DataFrame) -> dict:
    rows = [{"Expiry": r.expiry, "T (years)": f"{r.T:.3f}", "Quotes": r.n_quotes, "ATM vol": f"{100 * r.atm_vol:.1f}%",
             "SVI RMSE": f"{r.svi_rmse:.2f}", "Unconstrained RMSE": f"{r.free_rmse:.2f}",
             "Half-spread": f"{r.half_spread:.2f}", "Inside spread": f"{100 * r.svi_within_spread:.0f}%",
             "min g": f"{r.min_g:.1e}", "Repair": r.repair} for r in per.itertuples()]
    return {"columns": list(rows[0].keys()), "rows": rows}


def summary_table(per: pd.DataFrame, per_spread: pd.DataFrame, hold: dict) -> dict:
    cols = ["Measure", "Arbitrage-free SVI (paper weighting)", "Arbitrage-free SVI (spread weighting)",
            "Unconstrained SVI", "Unit"]

    def row(name, fmt, key_svi, key_free, unit):
        return dict(zip(cols, [name, fmt(per[key_svi]), fmt(per_spread[key_svi]), fmt(per[key_free]), unit]))

    n = len(per)
    rows = [row("Median RMSE across expiries", lambda s: f"{s.median():.2f}", "svi_rmse", "free_rmse", "vol points"),
            row("Median share of quotes inside bid-ask", lambda s: f"{100 * s.median():.0f}", "svi_within_spread",
                "free_within_spread", "%"),
            row("Expiries with butterfly arbitrage (min g < 0)", lambda s: f"{int((s < 0).sum())} / {n}", "min_g",
                "free_min_g", "count"),
            dict(zip(cols, ["Holdout RMSE (every n-th strike left out)", f"{hold['svi']['holdout_rmse']:.2f}", "n/a",
                            "n/a", "vol points"]))]
    return {"columns": cols, "rows": rows}

def main(argv=None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true", help="download a new option chain snapshot first")
    ap.add_argument("--skip-holdout", action="store_true", help="skip the refit used for the holdout check")
    ap.add_argument("--from-cache", action="store_true",
                    help="reuse the fits saved by the last full run (reports/.cache.pkl) and only redo outputs")
    args = ap.parse_args(argv)
    cfg, targets = load_config(), load_targets()
    t0 = time.time()
    out_dir, fig_dir = path("reports"), path("figures")
    out_dir.mkdir(exist_ok=True)
    fig_dir.mkdir(exist_ok=True)

    print("1/6 paper examples")
    rep = example_results(cfg, targets)
    rep_table, verdicts = replication_table(rep, targets, cfg)
    print("2/6 theorem checks")
    th = theorem_checks(cfg)

    cache = out_dir / ".cache.pkl"
    if args.from_cache:
        print("3-5/6 fits from cache")
        meta, panel, expiries, curve, fit, fit_spread, hold = pickle.loads(cache.read_bytes())
    else:
        print("3/6 option data")
        if args.refresh:
            download_snapshot(cfg)
        snap, meta = load_snapshot(cfg)
        panel, expiries, curve = build_panel(snap, meta, cfg)
        print("4/6 calibration")
        fit = calibrate(panel, cfg)
        # Sensitivity: the same recipe with each price error measured in units of that quote's half-spread.
        fit_spread = calibrate(panel, cfg, weighting="spread")
        print("5/6 holdout refit")
        hold = holdout_check(panel, cfg) if not args.skip_holdout else {"svi": {"holdout_rmse": float("nan")}}
        cache.write_bytes(pickle.dumps((meta, panel, expiries, curve, fit, fit_spread, hold)))
    per = evaluate(panel, expiries, fit, cfg)
    claim = claim_test(per, cfg)
    skew = skew_scaling(per, cfg)
    per_spread = evaluate(panel, expiries, fit_spread, cfg)
    claim_spread = claim_test(per_spread, cfg)
    spread_weighted = {"svi_rmse_median": float(per_spread["svi_rmse"].median()),
                       "svi_within_median": float(per_spread["svi_within_spread"].median()),
                       "n_with_arbitrage": int((per_spread["min_g"] < 0).sum()),
                       "n_rest_failing": claim_spread["n_rest_failing"], "n_rest": claim_spread["n_rest"],
                       "rest_median_within_spread": claim_spread["rest_median_within_spread"]}

    repairs = Counter(per["repair"])
    real = {
        "n_expiries": int(len(per)), "n_quotes": int(len(panel)),
        "n_stale_dropped": int(expiries["n_stale_dropped"].sum()),
        "T_min": float(per["T"].min()), "T_max": float(per["T"].max()),
        "first_expiry": per["expiry"].iloc[0], "last_expiry": per["expiry"].iloc[-1],
        "rate_curve": curve, "sqrt_ssvi": fit["ssvi"],
        "svi_rmse_median": float(per["svi_rmse"].median()), "svi_rmse_max": float(per["svi_rmse"].max()),
        "svi_median_abs_err_median": float(per["svi_median_abs_err"].median()),
        "half_spread_median": float(per["half_spread"].median()),
        "ssvi_rmse_median": float(per["ssvi_rmse"].median()),
        "free_rmse_median": float(per["free_rmse"].median()),
        "rmse_cost_median": float(per["svi_rmse"].median() - per["free_rmse"].median()),
        "svi_within_median": float(per["svi_within_spread"].median()),
        "n_err_above_half_spread": int((per["svi_median_abs_err"] > per["half_spread"]).sum()),
        "free_within_median": float(per["free_within_spread"].median()),
        "ssvi_within_median": float(per["ssvi_within_spread"].median()),
        "n_free_with_arbitrage": int((per["free_min_g"] < 0).sum()),
        "n_svi_with_arbitrage": int((per["min_g"] < 0).sum()),
        "svi_min_g_worst": float(per["min_g"].min()),
        "repairs": {k: int(repairs.get(k, 0)) for k in ("none", "call_wing", "put_wing", "both_wings", "unrepaired")},
        "max_calendar_gap_quoted": float(per["calendar_gap_quoted"].max()),
        "n_crossed_full_line": int((per["crossedness_next"] > 0).sum()),
        "max_crossedness_full_line": float(per["crossedness_next"].max()),
        "claim": claim, "holdout": hold, "skew": skew, "spread_weighted": spread_weighted,
        # Checks added in the recheck (config.yaml, recheck), after the results above were known.
        "lee": lee_check(fit, targets), "book_skew": book_skew_scaling(targets, cfg),
    }
    real["profile"] = snapshot_profile(*load_snapshot(cfg))
    real["skew_book_range"] = skew_on_range(per, real["book_skew"]["T_min"], real["book_skew"]["T_max"], cfg)
    results = {
        "generated_by": "python -m svi.run_all", "snapshot": meta,
        "replication": rep, "replication_verdicts": verdicts,
        "n_exact_match": int(sum(v for k, v in verdicts.items() if "Optimal" not in k)),
        "n_exact": int(sum(1 for k in verdicts if "Optimal" not in k)),
        "optimal_c_rel_gap": rel_gap(rep["optimal_boundary"]["c"], targets["example51_optimal"]["c"]),
        "theorems": th, "real": real,
        "tables": {"replication": rep_table, "theorems": theorem_table(th), "expiries": expiry_table(per),
                   "summary": summary_table(per, per_spread, hold)},
    }
    (out_dir / "results.json").write_text(json.dumps(_clean(results), indent=2), encoding="utf-8", newline="\n")
    per.to_csv(out_dir / "per_expiry.csv", index=False, lineterminator="\n")
    per_spread.to_csv(out_dir / "per_expiry_spread_weighted.csv", index=False, lineterminator="\n")
    cols = ["expiry", "root", "type", "strike", "bid", "ask", "T", "F", "D", "k", "iv_bid", "iv_mid", "iv_ask"]
    panel[cols].to_csv(out_dir / "iv_panel.csv", index=False, lineterminator="\n", float_format="%.8g")
    # Fitted raw-SVI parameters per expiry (final arbitrage-free fit, unconstrained fit, square-root SVI start),
    # so the notebook can redraw any slice without refitting.
    params = []
    for i, T in enumerate(fit["T"]):
        row = {"expiry": per.loc[np.isclose(per["T"], T), "expiry"].iloc[0], "T": float(T), "theta": float(fit["theta"][i])}
        for name in ("svi", "free", "ssvi"):
            row |= {f"{name}_{k}": v for k, v in fit[f"{name}_slices"][i].as_dict().items()}
        params.append(row)
    pd.DataFrame(params).to_csv(out_dir / "svi_params.csv", index=False, lineterminator="\n", float_format="%.12g")

    print("6/6 figures and documents")
    figures.fig_vogt(rep, targets, cfg, fig_dir / "fig1_vogt_repair.png")
    figures.fig_slices(panel, fit, per, 8, fig_dir / "fig2_spx_slices.png")
    figures.fig_surface(panel, fit, fig_dir / "fig3_total_variance.png")
    figures.fig_quality(per, per_spread, fig_dir / "fig4_fit_quality.png")
    figures.fig_skew(per, skew, real["book_skew"], targets, cfg, fig_dir / "fig5_skew_scaling.png")
    shutil.copytree(fig_dir, path("docs") / "figures", dirs_exist_ok=True)  # GitHub Pages serves docs/ only
    subprocess.run([sys.executable, str(ROOT / "tools" / "render.py")], check=True)
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
