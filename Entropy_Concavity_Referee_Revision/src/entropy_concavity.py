import math
from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np
from numpy.polynomial.hermite_e import hermeval
from numpy.polynomial.hermite import hermgauss
from scipy.special import gamma

SQRT2PI = math.sqrt(2.0 * math.pi)


def phi(x):
    x = np.asarray(x)
    return np.exp(-0.5 * x * x) / SQRT2PI


def He(n: int, x):
    coeff = np.zeros(n + 1)
    coeff[n] = 1.0
    return hermeval(x, coeff)


def generalized_gaussian_scale(p: float) -> float:
    if p <= 0:
        raise ValueError("p must be positive")
    return float((gamma(3.0 / p) / gamma(1.0 / p)) ** (p / 2.0))


def generalized_gaussian_abs_moment(p: float, r: float, a: float | None = None) -> float:
    if a is None:
        a = generalized_gaussian_scale(p)
    if r <= -1:
        raise ValueError("moment requires r > -1")
    return float(a ** (-r / p) * gamma((r + 1.0) / p) / gamma(1.0 / p))


def generalized_gaussian_endpoint(p: float) -> Dict[str, float]:
    """Weak-regularity endpoint formula for the standardized generalized Gaussian.

    The theorem is valid for p>3/2.  For 3/2<p<3 the pointwise fourth
    derivative of the density may be singular; the manuscript uses the
    mollification/weak-Sobolev extension rather than a C^4 density expansion.
    """
    if p <= 1.5:
        raise ValueError("p must exceed 3/2")
    a = generalized_gaussian_scale(p)
    m4 = generalized_gaussian_abs_moment(p, 4.0, a)
    kappa4 = m4 - 3.0
    evpp = a * p * (p - 1.0) * generalized_gaussian_abs_moment(p, p - 2.0, a)
    evpp2 = (a * p * (p - 1.0)) ** 2 * generalized_gaussian_abs_moment(p, 2.0 * p - 4.0, a)
    evp4 = (a * p) ** 4 * generalized_gaussian_abs_moment(p, 4.0 * p - 4.0, a)
    A = evpp2 - 2.0 * evpp + 1.0
    B = evpp2 - evp4 / 3.0
    curvature = -0.5 * A - kappa4 * B / 12.0
    return {"p": float(p), "a": float(a), "kappa4": float(kappa4), "A": float(A),
            "B": float(B), "Fpp_endpoint": float(curvature), "E_Vpp": float(evpp)}


def h4_relative_density_terms(a: float, q: float, t: float, x):
    eps = a * q * q
    z = t * (1.0 - t)
    S = (1.0 - t) ** 2 + t ** 2
    dz = 1.0 - 2.0 * t
    d2z = -2.0
    dS = -2.0 + 4.0 * t
    d2S = 4.0
    h4 = He(4, x)
    h8 = He(8, x)
    w = eps * S * h4 + eps * eps * z * z * h8
    wt = eps * dS * h4 + eps * eps * 2.0 * z * dz * h8
    wtt = eps * d2S * h4 + eps * eps * 2.0 * (dz * dz + z * d2z) * h8
    return w, wt, wtt


def gaussian_expectation_hermite_quadrature(func, nodes: int = 160) -> float:
    y, w = hermgauss(nodes)
    x = math.sqrt(2.0) * y
    vals = np.asarray(func(x), dtype=float)
    return float(np.dot(w, vals) / math.sqrt(math.pi))


def h4_curvature(a: float, q: float, t: float, nodes: int = 200) -> float:
    if not (0.0 <= a <= 0.01):
        raise ValueError("the theorem is stated for 0 <= a <= 0.01")
    if not (0.0 <= q <= 0.625):
        raise ValueError("the rigorous theorem is stated for q <= 5/8")
    if not (0.0 <= t <= 1.0):
        raise ValueError("t must lie in [0,1]")

    def integrand(x):
        w, wt, wtt = h4_relative_density_terms(a, q, t, x)
        R = 1.0 + w
        return -(wtt * np.log(R) + wt * wt / R)

    return gaussian_expectation_hermite_quadrature(integrand, nodes=nodes)


# Conservative upper bounds for the four absolute Gaussian moments used by the
# improved H4 certificate.  The companion verifier obtains the underlying
# moments by splitting at the real roots of He_4 and He_8 and integrating each
# polynomial-Gaussian piece at high precision.  These rounded ceilings retain a
# large gap to the computed values and make the final sign check rational.
H4_ABS_MOMENT_CEILINGS = {
    "C30": 1800,
    "C21": 86000,
    "C12": 13700000,
    "C03": 4800000000,
}


def h4_certificate_bound(epsilon: float) -> float:
    """Upper bound on F''/epsilon^2 used in the rigorous H4 theorem."""
    C30 = H4_ABS_MOMENT_CEILINGS["C30"]
    C21 = H4_ABS_MOMENT_CEILINGS["C21"]
    C12 = H4_ABS_MOMENT_CEILINGS["C12"]
    C03 = H4_ABS_MOMENT_CEILINGS["C03"]
    e = float(epsilon)
    if not (0 < e < 1/6):
        raise ValueError("epsilon must lie in (0,1/6)")
    B = e / (1.0 - 6.0 * e) ** 2 * (
        6.0 * C30 + 2.3 * e * C21 + (713.0 / 3200.0) * e**2 * C12 + (41.0 / 6400.0) * e**3 * C03
    )
    return -48.0 + 2520.0 * e**2 + B


def local_gaussian_polynomial(eta):
    eta = np.asarray(eta)
    return 2.0 * eta**3 - 2.0 * eta**2 - 5.0 * eta + 1.0


def local_gaussian_threshold() -> float:
    roots = np.roots([2.0, -2.0, -5.0, 1.0])
    roots = [r.real for r in roots if abs(r.imag) < 1e-12 and 0 < r.real < 1]
    return float(roots[0])


def outer_thresholds() -> Tuple[float, float]:
    A_plus = (29.0 + 4.0 * math.sqrt(7.0)) / 729.0
    A_minus = ((1.0 + math.sqrt(210.0)) / 209.0) ** 2
    return A_plus, A_minus


def conditional_outer_thresholds() -> Tuple[float, float]:
    """Thresholds after imposing the auxiliary inequality A >= 2 delta."""
    return 1.0 / 26.0, 1.0 / 208.0


def hermite_relative_density(coeffs: Dict[int, float], x):
    out = np.ones_like(np.asarray(x), dtype=float)
    for n, c in coeffs.items():
        out = out + c * He(n, x) / math.sqrt(math.factorial(n))
    return out


def hermite_output_relative_density(coeffs: Dict[int, float], q: float, t: float, x):
    x = np.asarray(x)
    even = sorted(coeffs)
    out_coeff = {0: 1.0}
    for n, cn in [(0, 1.0)] + [(n, coeffs[n]) for n in even]:
        for m, cm in [(0, 1.0)] + [(m, coeffs[m]) for m in even]:
            if n == 0 and m == 0:
                continue
            k = n + m
            factor = cn * cm * q ** ((n + m) / 2.0) * (1.0 - t) ** (n / 2.0) * t ** (m / 2.0)
            factor *= math.sqrt(math.factorial(k) / (math.factorial(n) * math.factorial(m)))
            out_coeff[k] = out_coeff.get(k, 0.0) + factor
    R = np.ones_like(x, dtype=float)
    for k, ck in out_coeff.items():
        if k:
            R += ck * He(k, x) / math.sqrt(math.factorial(k))
    return R


@dataclass
class ScanResult:
    max_curvature: float
    coeffs: Dict[int, float]
    t: float


def random_hermite_search(seed: int = 20260920, directions: int = 100, nodes: int = 120,
                          q: float = 0.5, max_order: int = 10) -> ScanResult:
    """Exploratory search only; it is not a proof or global admissibility test."""
    rng = np.random.default_rng(seed)
    x_screen = np.linspace(-12, 12, 2401)
    t_grid = np.array([0.0, 1e-4, 1e-3, 5e-3, 1e-2, .025, .05, .1, .15, .2, .3, .4, .5])
    orders = list(range(4, max_order + 1, 2))
    best = ScanResult(max_curvature=-np.inf, coeffs={}, t=0.0)
    for _ in range(directions):
        d = rng.normal(size=len(orders)); d /= np.linalg.norm(d)
        lo, hi = 0.0, 0.08

        def admissible(amp):
            coeffs = {n: amp * di for n, di in zip(orders, d)}
            P = hermite_relative_density(coeffs, x_screen)
            if np.min(P) <= 0:
                return False
            dx = x_screen[1] - x_screen[0]
            logp = -0.5 * x_screen*x_screen + np.log(P)
            sec = (logp[2:] - 2*logp[1:-1] + logp[:-2]) / dx**2
            return bool(np.max(sec[np.isfinite(sec)]) <= 2e-3)

        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if admissible(mid): lo = mid
            else: hi = mid
        for frac in (0.25, 0.65, 0.97):
            amp = frac * lo
            coeffs = {n: amp * di for n, di in zip(orders, d)}
            for t in t_grid:
                h = 2e-4 if 5e-4 < t < .499 else 1e-4
                ts = [max(0.0, t-h), t, min(0.5, t+h)]
                if ts[0] == ts[1] or ts[1] == ts[2]:
                    continue
                vals = []
                for tt in ts:
                    def ent_integrand(x):
                        R = hermite_output_relative_density(coeffs, q, tt, x)
                        return -R*np.log(R)
                    vals.append(gaussian_expectation_hermite_quadrature(ent_integrand, nodes=nodes))
                curv = (vals[2]-2*vals[1]+vals[0])/(h*h)
                if curv > best.max_curvature:
                    best = ScanResult(float(curv), coeffs.copy(), float(t))
    return best
