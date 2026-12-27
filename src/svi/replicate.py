"""Everything in the paper that can be recomputed exactly: Examples 3.1 and 5.1, Remark 5.1, Theorems 4.1-4.2."""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq, minimize

from .arbitrage import grid, min_g, right_wing_ok
from .black import otm_price
from .formulas import (JumpWings, RawSVI, guaranteed_wing, jw_to_raw, phi_power_damped, raw_g, raw_to_jw,
                       ssvi_butterfly_conditions, ssvi_g, ssvi_w)


def vogt_smile(targets: dict) -> tuple[RawSVI, float]:
    r = targets["example31_vogt_raw"]
    return RawSVI(a=r["a"], b=r["b"], rho=r["rho"], m=r["m"], sigma=r["sigma"]), r["t"]


def with_wing(j: JumpWings, c: float, v_tilde: float) -> JumpWings:
    return JumpWings(v=j.v, psi=j.psi, p=j.p, c=c, v_tilde=v_tilde)


def optimal_by_boundary(j: JumpWings, t: float, k: np.ndarray) -> float:
    """Largest call wing c (v_tilde unchanged) for which min g >= 0: where the penalised optimum must sit."""
    c_safe, _ = guaranteed_wing(j)
    f = lambda c: min_g(jw_to_raw(with_wing(j, c, j.v_tilde), t), k)[0]
    if f(c_safe) < 0:
        raise RuntimeError("guaranteed wing still arbitrageable with v_tilde unchanged")
    return brentq(f, c_safe, j.c, xtol=1e-12)


def optimal_by_price_fit(j: JumpWings, t: float, k_check: np.ndarray, k_fit: np.ndarray, penalty: float) -> dict:
    """Example 5.1 as described: squared option-price differences plus a large butterfly penalty, over (c, v_tilde).

    Prices are out-of-the-money Black prices in forward units on `k_fit`. The search box is the one the paper's
    continuity argument uses: c between the guaranteed and original wing, v_tilde between the original and
    the guaranteed minimum variance.
    """
    c_safe, vt_safe = guaranteed_wing(j)
    target = otm_price(k_fit, jw_to_raw(j, t).w(k_fit), k_fit >= 0)

    def sse(c, vt):
        p = jw_to_raw(with_wing(j, c, vt), t)
        return float(np.sum((otm_price(k_fit, p.w(k_fit), k_fit >= 0) - target) ** 2)), p

    scale = sse(c_safe, vt_safe)[0]  # objective is ~1e-7 in price units; rescale so tolerances mean something

    def objective(x):
        try:
            err, p = sse(*x)
        except ValueError:
            return 1e6
        if not p.is_valid():
            return 1e6
        return err / scale + penalty * max(0.0, -min_g(p, k_check)[0]) ** 2

    lo_c, hi_c = c_safe, j.c
    lo_v, hi_v = min(j.v_tilde, vt_safe), max(j.v_tilde, vt_safe)
    simplex = [[lo_c + f1 * (hi_c - lo_c), lo_v + f2 * (hi_v - lo_v)] for f1, f2 in ((0.1, 0.9), (0.5, 0.5), (0.2, 0.1))]
    res = minimize(objective, x0=simplex[0], method="Nelder-Mead", bounds=[(lo_c, hi_c), (lo_v, hi_v)],
                   options={"initial_simplex": simplex, "xatol": 1e-10, "fatol": 1e-14, "maxiter": 20000, "maxfev": 40000})
    err, p = sse(*res.x)
    return {"c": float(res.x[0]), "v_tilde": float(res.x[1]), "min_g": min_g(p, k_check)[0], "sse": err,
            "converged": bool(res.success)}


def price_sse(j: JumpWings, t: float, k_fit: np.ndarray, c: float, v_tilde: float) -> float:
    """Squared OTM price differences (forward units) between a repaired smile and the original Vogt smile."""
    target = otm_price(k_fit, jw_to_raw(j, t).w(k_fit), k_fit >= 0)
    p = jw_to_raw(with_wing(j, c, v_tilde), t)
    return float(np.sum((otm_price(k_fit, p.w(k_fit), k_fit >= 0) - target) ** 2))


def rel_gap(ours: float, paper: float) -> float:
    return abs(ours - paper) / abs(paper)


def example_results(cfg: dict, targets: dict) -> dict:
    rc = cfg["replication"]
    k_check, k_fit = grid(rc["check_grid"]), grid(rc["optimal_fit_grid"])
    p, t = vogt_smile(targets)
    j = raw_to_jw(p, t)
    g_min, g_at = min_g(p, k_check)
    c_safe, vt_safe = guaranteed_wing(j)
    p_safe = jw_to_raw(with_wing(j, c_safe, vt_safe), t)
    c_boundary = optimal_by_boundary(j, t, k_check)
    fit = optimal_by_price_fit(j, t, k_check, k_fit, rc["butterfly_penalty"])
    po = targets["example51_optimal"]
    p_opt_paper = jw_to_raw(with_wing(j, po["c"], po["v_tilde"]), t)
    sse_paper = price_sse(j, t, k_fit, po["c"], po["v_tilde"])
    sse_boundary = price_sse(j, t, k_fit, c_boundary, j.v_tilde)
    return {
        "vogt": {"raw": p.as_dict(), "t": t, "min_g": g_min, "min_g_at_k": g_at,
                 "negative_region": negative_region(p, k_check), "right_wing_ok": right_wing_ok(p)},
        "jw": j.as_dict(),
        "guaranteed": {"c": c_safe, "v_tilde": vt_safe, "min_g": min_g(p_safe, k_check)[0]},
        "optimal_boundary": {"c": c_boundary, "v_tilde": j.v_tilde},
        "optimal_price_fit": fit,
        "paper_optimal_min_g": min_g(p_opt_paper, k_check)[0],
        "paper_optimal_sse": sse_paper,
        "boundary_sse": sse_boundary,
        "paper_sse_excess_pct": 100 * (sse_paper / sse_boundary - 1),
        "remark51": {"lhs_v_1_minus_rho2": j.v * (1 - p.rho**2), "rhs_v_tilde": j.v_tilde,
                     "condition_holds": bool(j.v * (1 - p.rho**2) < j.v_tilde)},
    }


def negative_region(p: RawSVI, k: np.ndarray) -> list[float]:
    neg = k[raw_g(p, k) < 0]
    return [float(neg.min()), float(neg.max())] if neg.size else []


def theorem_checks(cfg: dict) -> dict:
    """Monte Carlo check of Theorem 4.2 (sufficient), Lemma 4.2 (condition 1 necessary) and Remark 4.4 / (4.5)."""
    tc = cfg["replication"]["theorem_check"]
    rng = np.random.default_rng(tc["seed"])
    z = np.linspace(-tc["k_max_scaled"], tc["k_max_scaled"], int(tc["n_k"]))
    n = int(tc["n_draws"])

    ok_min, bad_neg = [], 0
    for _ in range(n):
        theta = rng.uniform(1e-3, tc["theta_max"])
        rho = rng.uniform(-0.99, 0.99)
        s = theta * (1 + abs(rho))
        phi_max = min(4 / s, np.sqrt(4 / s))
        phi = rng.uniform(1e-3, 1.0) * phi_max * (1 - 1e-9)
        c1, c2 = ssvi_butterfly_conditions(theta, rho, phi)
        assert c1 and c2
        ok_min.append(float(np.min(ssvi_g(z / phi, theta, rho, phi))))
        # Same draw pushed past condition 1: Lemma 4.2 says butterfly arbitrage must appear.
        phi_bad = 4 / s * rng.uniform(1.05, 3.0)
        bad_neg += int(np.min(ssvi_g(z / phi_bad, theta, rho, phi_bad)) < 0)

    # Remark 4.4: phi from (4.5) with eta (1 + |rho|) <= 2 is said to give a surface free of static arbitrage.
    # Checked separately for gamma <= 1/2 and gamma > 1/2, on log-spaced theta (problems sit at small theta).
    r44 = cfg["replication"]["remark44_check"]
    thetas = np.geomspace(r44["theta_min"], r44["theta_max"], int(r44["n_theta"]))
    k_cal = np.linspace(-3, 3, 241)
    remark44 = {}
    for label, (g_lo, g_hi) in (("gamma_le_half", (0.01, 0.5)), ("gamma_gt_half", (0.5, 0.99))):
        cal_bad = cond_fail = real_arb = 0
        for _ in range(int(r44["n_draws"])):
            rho = rng.uniform(-0.99, 0.99)
            gamma = rng.uniform(g_lo, g_hi)
            eta = rng.uniform(0.01, 1.0) * 2 / (1 + abs(rho))
            phi = phi_power_damped(thetas, eta, gamma)
            W = np.array([ssvi_w(k_cal, th, rho, ph) for th, ph in zip(thetas, phi)])
            cal_bad += int(np.any(np.diff(W, axis=0) < -1e-14))
            c1, c2 = ssvi_butterfly_conditions(thetas, rho, phi)
            if not (c1.all() and c2.all()):
                cond_fail += 1
                worst = min(float(np.min(ssvi_g(z / ph, th, rho, ph))) for th, ph in zip(thetas, phi))
                real_arb += int(worst < -1e-12)
        remark44[label] = {"draws": int(r44["n_draws"]), "calendar_violations": cal_bad,
                           "sufficient_condition_failures": cond_fail, "actual_butterfly_arbitrage": real_arb}

    return {"n_draws": n, "theorem42_min_g": float(np.min(ok_min)),
            "theorem42_violations": int(np.sum(np.array(ok_min) < -1e-12)),
            "lemma42_share_negative": bad_neg / n, "remark44": remark44}
