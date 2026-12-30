"""Unit tests for the formulas plus checks that the published results still match the paper and the README."""
import json
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from svi.arbitrage import crossedness, grid, min_g
from svi.black import implied_total_variance, otm_price
from svi.calibrate import isotonic_increasing
from svi.config import ROOT, load_config, load_targets
from svi.data import stale_quote_mask
from svi.formulas import (JumpWings, RawSVI, guaranteed_wing, jw_to_raw, natural_to_raw, raw_g, raw_to_jw,
                          raw_to_natural, risk_neutral_density, ssvi_g, ssvi_to_raw, ssvi_w, ssvi_butterfly_conditions)
from svi.replicate import example_results, vogt_smile

CFG, TARGETS = load_config(), load_targets()
RNG = np.random.default_rng(0)


def random_raw(n):
    for _ in range(n):
        yield RawSVI(a=RNG.uniform(0.0, 0.05), b=RNG.uniform(0.05, 0.5), rho=RNG.uniform(-0.9, 0.9),
                     m=RNG.uniform(-0.3, 0.3), sigma=RNG.uniform(0.05, 0.5))


def test_natural_round_trip():
    for p in random_raw(50):
        q = natural_to_raw(raw_to_natural(p))
        assert np.allclose([q.a, q.b, q.rho, q.m, q.sigma], [p.a, p.b, p.rho, p.m, p.sigma], atol=1e-10)


def test_jw_round_trip():
    for p in random_raw(50):
        t = RNG.uniform(0.1, 2.0)
        q = jw_to_raw(raw_to_jw(p, t), t)
        k = np.linspace(-2, 2, 41)
        assert np.allclose(q.w(k), p.w(k), atol=1e-10)


def test_derivatives_match_finite_differences():
    p, _ = vogt_smile(TARGETS)
    k, h = np.linspace(-1.5, 1.5, 31), 1e-5
    assert np.allclose(p.dw(k), (p.w(k + h) - p.w(k - h)) / (2 * h), atol=1e-7)
    assert np.allclose(p.d2w(k), (p.w(k + h) - 2 * p.w(k) + p.w(k - h)) / h**2, atol=1e-4)


def test_density_equals_second_strike_derivative_of_call_price():
    """Breeden-Litzenberger: the Lemma 2.2 density must equal d^2 C / dK^2 (F = 1)."""
    p = RawSVI(a=0.02, b=0.2, rho=-0.4, m=0.05, sigma=0.2)
    K, h = np.linspace(0.6, 1.5, 19), 1e-4
    call = lambda K: otm_price(np.log(K), p.w(np.log(K)), True)  # Black call formula, valid at any strike
    bl = (call(K + h) - 2 * call(K) + call(K - h)) / h**2
    k = np.log(K)
    dens = risk_neutral_density(p.w(k), p.dw(k), p.d2w(k), k) / K  # density in K, not in k
    assert np.allclose(bl, dens, rtol=1e-3, atol=1e-4)


def test_implied_variance_inverts_black():
    for k, w, call in [(-0.3, 0.02, False), (0.0, 0.1, True), (0.2, 0.05, True), (-0.05, 0.001, False)]:
        assert implied_total_variance(float(otm_price(k, w, call)), k, call) == pytest.approx(w, rel=1e-8)
    assert np.isnan(implied_total_variance(1.5, 0.1, True))


def test_ssvi_matches_its_raw_form_and_theorem42():
    theta, rho, phi = 0.04, -0.6, 2.0
    k = np.linspace(-3, 3, 61)
    assert np.allclose(ssvi_w(k, theta, rho, phi), ssvi_to_raw(theta, rho, phi).w(k), atol=1e-12)
    c1, c2 = ssvi_butterfly_conditions(theta, rho, phi)
    if c1 and c2:
        assert np.min(ssvi_g(np.linspace(-20, 20, 4001), theta, rho, phi)) >= 0


def test_crossedness():
    lo = RawSVI(a=0.01, b=0.1, rho=-0.5, m=0.0, sigma=0.1)
    hi = RawSVI(a=0.03, b=0.1, rho=-0.5, m=0.0, sigma=0.1)
    k = np.linspace(-5, 5, 2001)
    assert crossedness(lo, hi, k) == 0.0
    assert crossedness(hi, lo, k) == pytest.approx(0.02)
    tilted = RawSVI(a=0.01, b=0.1, rho=0.5, m=0.0, sigma=0.1)
    assert crossedness(tilted, lo, k) > 0  # crosses: tilted sits above on the right


def test_isotonic():
    assert np.allclose(isotonic_increasing(np.array([1.0, 3.0, 2.0, 4.0])), [1.0, 2.5, 2.5, 4.0])


def test_stale_filter_removes_a_convexity_breaker():
    k = np.linspace(0.0, 0.2, 11)
    price = otm_price(k, 0.04, True)
    price[5] += 0.01  # one stale quote far above its neighbours
    df = pd.DataFrame({"k": k, "price": price, "type": "call", "bid": price * 0.99, "ask": price * 1.01,
                       "D": 1.0, "F": 1.0})
    mask = stale_quote_mask(df, 1.0)
    assert mask[5] and mask.sum() == 1


def test_paper_example_numbers():
    rep = example_results(CFG, TARGETS)
    tol = CFG["replication"]["tolerance_exact_rel"]
    for key in ("v", "psi", "p", "c", "v_tilde"):
        assert rep["jw"][key] == pytest.approx(TARGETS["example51_jw"][key], rel=tol)
    for key in ("c", "v_tilde"):
        assert rep["guaranteed"][key] == pytest.approx(TARGETS["example51_guaranteed"][key], rel=tol)
    assert (rep["vogt"]["min_g"] < 0) == TARGETS["figure1_claim"]["g_negative"]
    assert rep["remark51"]["condition_holds"] == TARGETS["remark51_claim"]["condition_holds"]
    assert rep["guaranteed"]["min_g"] >= 0
    # Our optimum sits on the arbitrage boundary; the direct search agrees with the boundary.
    k = grid(CFG["replication"]["check_grid"])
    p_opt = jw_to_raw(JumpWings(**{**rep["jw"], "c": rep["optimal_boundary"]["c"]}), rep["vogt"]["t"])
    assert abs(min_g(p_opt, k)[0]) < 1e-8
    assert rep["optimal_price_fit"]["c"] == pytest.approx(rep["optimal_boundary"]["c"], rel=1e-3)


def test_guaranteed_wing_formula():
    j = JumpWings(**{k: TARGETS["example51_jw"][k] for k in ("v", "psi", "p", "c", "v_tilde")})
    c, vt = guaranteed_wing(j)
    assert c == pytest.approx(j.p + 2 * j.psi)
    assert vt == pytest.approx(4 * j.v * j.p * c / (j.p + c) ** 2)


results_file = ROOT / "reports" / "results.json"


@pytest.mark.skipif(not results_file.exists(), reason="run python -m svi.run_all first")
def test_results_file_consistent():
    res = json.loads(results_file.read_text(encoding="utf-8"))
    real = res["real"]
    assert sum(real["repairs"].values()) == real["n_expiries"]
    assert len(res["tables"]["expiries"]["rows"]) == real["n_expiries"]
    per = pd.read_csv(ROOT / "reports" / "per_expiry.csv")
    assert real["svi_rmse_median"] == pytest.approx(per["svi_rmse"].median())
    assert real["claim"]["threshold"] == CFG["claims"]["within_spread_share_min"]


@pytest.mark.skipif(not results_file.exists(), reason="run python -m svi.run_all first")
def test_documents_in_sync_with_results():
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "render.py"), "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr


def test_notebook_text_in_sync_with_results():
    if not (ROOT / "reports" / "results.json").exists():
        pytest.skip("run python -m svi.run_all first")
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "make_notebook.py"), "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr


def test_render_writes_yes_no_values_as_words():
    sys.path.insert(0, str(ROOT / "tools"))
    from render import render_text
    ctx = {"results": {"a": True, "b": False}}
    assert render_text("{{results.a?passes|fails}} {{results.b?passes|fails}}", ctx) == "passes fails"


def test_power_slope_recovers_a_known_power():
    from svi.realdata import power_slope
    T = np.geomspace(0.05, 2.0, 20)
    out = power_slope(T, -0.3 * T ** -0.5, CFG)
    assert out["slope"] == pytest.approx(-0.5, abs=1e-12)
    assert out["sqrt_svi_inside_ci"]


def test_book_table_is_converted_to_vol_skew():
    from svi.realdata import book_skew_scaling
    b = TARGETS["book_table31"]
    assert len(b["T_years"]) == len(b["atm_variance"]) == len(b["atm_variance_skew"]) == len(b["expiry"])
    out = book_skew_scaling(TARGETS, CFG)
    # the one-day expiry is below the minimum expiry and is left out
    assert out["n_expiries"] == sum(t >= CFG["extension"]["skew_min_years"] for t in b["T_years"])


def test_lee_check_counts_steep_wings():
    from svi.realdata import lee_check
    ok, steep = RawSVI(0.01, 0.5, -0.5, 0.0, 0.1), RawSVI(0.01, 1.8, 0.4, 0.0, 0.1)  # wing slopes 0.75 and 2.52
    out = lee_check({"svi_slices": [ok], "free_slices": [ok, steep]}, TARGETS)
    assert out["svi"]["n_above"] == 0 and out["free"]["n_above"] == 1
