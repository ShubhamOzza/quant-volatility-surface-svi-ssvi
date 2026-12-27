"""SVI and SSVI formulas from Gatheral & Jacquier (2014). Equation numbers refer to the paper.

All smiles are in total implied variance w(k) = sigma_BS(k)^2 * t, with k = log(K / F).
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np


# ---------------------------------------------------------------- raw SVI (3.1)
@dataclass
class RawSVI:
    a: float
    b: float
    rho: float
    m: float
    sigma: float

    def as_dict(self) -> dict:
        return asdict(self)

    def w(self, k):
        x = np.asarray(k, dtype=float) - self.m
        return self.a + self.b * (self.rho * x + np.sqrt(x * x + self.sigma**2))

    def dw(self, k):
        x = np.asarray(k, dtype=float) - self.m
        return self.b * (self.rho + x / np.sqrt(x * x + self.sigma**2))

    def d2w(self, k):
        x = np.asarray(k, dtype=float) - self.m
        return self.b * self.sigma**2 / (x * x + self.sigma**2) ** 1.5

    def is_valid(self) -> bool:
        """Parameter domain of (3.1): b >= 0, |rho| < 1, sigma > 0, a + b sigma sqrt(1 - rho^2) >= 0."""
        return (self.b >= 0 and abs(self.rho) < 1 and self.sigma > 0
                and self.a + self.b * self.sigma * np.sqrt(1 - self.rho**2) >= 0)


def g_function(w, dw, d2w, k):
    """Equation (2.1). A slice has no butterfly arbitrage iff g >= 0 everywhere (Lemma 2.2)."""
    k = np.asarray(k, dtype=float)
    return (1 - k * dw / (2 * w)) ** 2 - dw**2 / 4 * (1 / w + 0.25) + d2w / 2


def raw_g(p: RawSVI, k):
    return g_function(p.w(k), p.dw(k), p.d2w(k), k)


def risk_neutral_density(w, dw, d2w, k):
    """Proof of Lemma 2.2: p(k) = g(k) / sqrt(2 pi w) * exp(-d_-^2 / 2)."""
    d_minus = -k / np.sqrt(w) - np.sqrt(w) / 2
    return g_function(w, dw, d2w, k) / np.sqrt(2 * np.pi * w) * np.exp(-d_minus**2 / 2)


# ---------------------------------------------------------------- natural SVI (3.2) and Lemma 3.1
@dataclass
class NaturalSVI:
    delta: float
    mu: float
    rho: float
    omega: float
    zeta: float


def natural_to_raw(n: NaturalSVI) -> RawSVI:
    """Equation (3.3)."""
    return RawSVI(a=n.delta + n.omega / 2 * (1 - n.rho**2), b=n.omega * n.zeta / 2, rho=n.rho,
                  m=n.mu - n.rho / n.zeta, sigma=np.sqrt(1 - n.rho**2) / n.zeta)


def raw_to_natural(p: RawSVI) -> NaturalSVI:
    """Equation (3.4)."""
    s = np.sqrt(1 - p.rho**2)
    omega = 2 * p.b * p.sigma / s
    return NaturalSVI(delta=p.a - omega / 2 * (1 - p.rho**2), mu=p.m + p.rho * p.sigma / s, rho=p.rho,
                      omega=omega, zeta=s / p.sigma)


# ---------------------------------------------------------------- SVI jump-wings (3.5) and Lemma 3.2
@dataclass
class JumpWings:
    v: float
    psi: float
    p: float
    c: float
    v_tilde: float

    def as_dict(self) -> dict:
        return asdict(self)


def raw_to_jw(p: RawSVI, t: float) -> JumpWings:
    """Equation (3.5)."""
    r = np.sqrt(p.m**2 + p.sigma**2)
    v = (p.a + p.b * (-p.rho * p.m + r)) / t
    sw = np.sqrt(v * t)
    return JumpWings(v=v,
                     psi=p.b / (2 * sw) * (-p.m / r + p.rho),
                     p=p.b * (1 - p.rho) / sw,
                     c=p.b * (1 + p.rho) / sw,
                     v_tilde=(p.a + p.b * p.sigma * np.sqrt(1 - p.rho**2)) / t)


def jw_to_raw(j: JumpWings, t: float) -> RawSVI:
    """Lemma 3.2 (requires beta in [-1, 1], i.e. -p <= 2 psi <= c)."""
    wt = j.v * t
    sw = np.sqrt(wt)
    b = sw / 2 * (j.c + j.p)
    rho = 1 - j.p * sw / b
    beta = rho - 2 * j.psi * sw / b
    if not -1 <= beta <= 1:
        raise ValueError(f"beta = {beta:.6f} outside [-1, 1]: the smile would not be convex")
    if beta == 0:
        raise ValueError("beta = 0: alpha is infinite (m = 0 case not reachable through this branch)")
    alpha = np.sign(beta) * np.sqrt(1 / beta**2 - 1)
    denom = b * (-rho + np.sign(alpha) * np.sqrt(1 + alpha**2) - alpha * np.sqrt(1 - rho**2))
    m = (j.v - j.v_tilde) * t / denom
    s = np.sqrt(1 - rho**2)
    if m == 0:
        # sigma = (v t - a) / b together with a = v_tilde t - b sigma s gives sigma = (v - v_tilde) t / (b (1 - s))
        sigma = (j.v - j.v_tilde) * t / (b * (1 - s))
    else:
        sigma = alpha * m
    a = j.v_tilde * t - b * sigma * s
    return RawSVI(a=a, b=b, rho=rho, m=m, sigma=sigma)


def guaranteed_wing(j: JumpWings) -> tuple[float, float]:
    """Section 5.1: keep (v, psi, p); c' = p + 2 psi and v_tilde' = 4 v p c' / (p + c')^2 remove butterfly arbitrage."""
    c_new = j.p + 2 * j.psi
    return c_new, j.v * 4 * j.p * c_new / (j.p + c_new) ** 2


# ---------------------------------------------------------------- SSVI (4.1)
def phi_heston(theta, lam):
    """Example 4.1."""
    x = lam * np.asarray(theta, dtype=float)
    return 1 / x * (1 - (1 - np.exp(-x)) / x)


def phi_power(theta, eta, gamma):
    """Example 4.2: phi = eta * theta^-gamma. gamma = 1/2 is 'square-root SVI'."""
    return eta * np.asarray(theta, dtype=float) ** (-gamma)


def phi_power_damped(theta, eta, gamma):
    """Equation (4.5): phi = eta / (theta^gamma (1 + theta)^(1 - gamma))."""
    th = np.asarray(theta, dtype=float)
    return eta / (th**gamma * (1 + th) ** (1 - gamma))


def ssvi_w(k, theta, rho, phi):
    k = np.asarray(k, dtype=float)
    z = phi * k
    return theta / 2 * (1 + rho * z + np.sqrt((z + rho) ** 2 + 1 - rho**2))


def ssvi_dw(k, theta, rho, phi):
    z = phi * np.asarray(k, dtype=float)
    return theta * phi / 2 * (rho + (z + rho) / np.sqrt((z + rho) ** 2 + 1 - rho**2))


def ssvi_d2w(k, theta, rho, phi):
    z = phi * np.asarray(k, dtype=float)
    return theta * phi**2 / 2 * (1 - rho**2) / ((z + rho) ** 2 + 1 - rho**2) ** 1.5


def ssvi_g(k, theta, rho, phi):
    return g_function(ssvi_w(k, theta, rho, phi), ssvi_dw(k, theta, rho, phi), ssvi_d2w(k, theta, rho, phi), k)


def ssvi_to_raw(theta: float, rho: float, phi: float) -> RawSVI:
    """An SSVI slice is natural SVI with (Delta, mu, rho, omega, zeta) = (0, 0, rho, theta, phi)."""
    return natural_to_raw(NaturalSVI(delta=0.0, mu=0.0, rho=rho, omega=theta, zeta=phi))


def ssvi_butterfly_conditions(theta, rho, phi) -> tuple[np.ndarray, np.ndarray]:
    """Theorem 4.2: (1) theta phi (1 + |rho|) < 4, (2) theta phi^2 (1 + |rho|) <= 4."""
    th = np.asarray(theta, dtype=float)
    return th * phi * (1 + abs(rho)) < 4, th * phi**2 * (1 + abs(rho)) <= 4


def ssvi_calendar_upper(rho: float) -> float:
    """Theorem 4.1: upper bound on d(theta phi)/d theta, in units of phi."""
    return np.inf if rho == 0 else (1 + np.sqrt(1 - rho**2)) / rho**2


def ssvi_asymptotic_g(theta, rho, phi, side: int = 1):
    """Proof of Lemma 4.2: limit of g as k -> +inf (side=1) or -inf (side=-1)."""
    return (16 - theta**2 * phi**2 * (1 + side * rho) ** 2) / 64
