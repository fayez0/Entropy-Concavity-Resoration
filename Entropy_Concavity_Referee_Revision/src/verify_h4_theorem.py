from __future__ import annotations
from fractions import Fraction
from pathlib import Path
import json
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

mp.mp.dps = 90
SQRT2PI = mp.sqrt(2 * mp.pi)


def phi(x):
    if x == mp.inf:
        return mp.mpf('0')
    return mp.e**(-x*x/2) / SQRT2PI


def Phi(x):
    if x == mp.inf:
        return mp.mpf('1')
    return (1 + mp.erf(x / mp.sqrt(2))) / 2


def gaussian_monomial_integrals(a, b, nmax):
    vals = [mp.mpf('0')] * (nmax + 1)
    vals[0] = Phi(b) - Phi(a)
    if nmax >= 1:
        vals[1] = phi(a) - phi(b)
    for n in range(2, nmax + 1):
        left = mp.mpf('0') if a == 0 and n > 1 else (a**(n-1) * phi(a))
        right = mp.mpf('0') if b == mp.inf else (b**(n-1) * phi(b))
        vals[n] = left - right + (n-1) * vals[n-2]
    return vals


def poly_mul(a, b):
    out = [mp.mpf('0')] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i+j] += ai * bj
    return out


def poly_pow(a, n):
    out = [mp.mpf('1')]
    for _ in range(n):
        out = poly_mul(out, a)
    return out


def poly_integral(coeffs, a, b):
    Is = gaussian_monomial_integrals(a, b, len(coeffs)-1)
    return mp.fsum(c * I for c, I in zip(coeffs, Is))


# Probabilists' Hermite polynomials in ascending powers.
H4 = [mp.mpf(3), mp.mpf(0), mp.mpf(-6), mp.mpf(0), mp.mpf(1)]
H8 = [mp.mpf(105), mp.mpf(0), mp.mpf(-420), mp.mpf(0), mp.mpf(210), mp.mpf(0), mp.mpf(-28), mp.mpf(0), mp.mpf(1)]

# Positive real roots; these are independently checkable from the exact integer polynomials.
roots4 = sorted([r for r in mp.polyroots(list(reversed(H4)), maxsteps=200) if abs(mp.im(r)) < mp.mpf('1e-70') and mp.re(r) > 0])
roots8 = sorted([r for r in mp.polyroots(list(reversed(H8)), maxsteps=500, error=False) if abs(mp.im(r)) < mp.mpf('1e-70') and mp.re(r) > 0])
roots4 = [mp.re(r) for r in roots4]
roots8 = [mp.re(r) for r in roots8]


def signed_abs_expectation(poly, sign_roots, sign_at_zero):
    bounds = [mp.mpf('0')] + sign_roots + [mp.inf]
    total = mp.mpf('0')
    sign = mp.mpf(sign_at_zero)
    for a, b in zip(bounds[:-1], bounds[1:]):
        total += sign * poly_integral(poly, a, b)
        sign = -sign
    return 2 * total


P30 = poly_pow(H4, 3)                       # sign = sign(H4), H4(0)>0
P21 = poly_mul(poly_pow(H4, 2), H8)        # sign = sign(H8), H8(0)>0
P12 = poly_mul(H4, poly_pow(H8, 2))        # sign = sign(H4)
P03 = poly_pow(H8, 3)                      # sign = sign(H8)

moments = {
    "E_abs_H4_cubed": signed_abs_expectation(P30, roots4, +1),
    "E_H4sq_abs_H8": signed_abs_expectation(P21, roots8, +1),
    "E_abs_H4_H8sq": signed_abs_expectation(P12, roots4, +1),
    "E_abs_H8_cubed": signed_abs_expectation(P03, roots8, +1),
}

ceilings = {
    "E_abs_H4_cubed": 1800,
    "E_H4sq_abs_H8": 86000,
    "E_abs_H4_H8sq": 13700000,
    "E_abs_H8_cubed": 4800000000,
}

for key, val in moments.items():
    assert val < ceilings[key], (key, val, ceilings[key])

# The theorem is stated up to q=5/8 and a=1/100. Then epsilon=a q^2 <= 1/256.
e = Fraction(1, 256)
C30, C21, C12, C03 = 1800, 86000, 13700000, 4800000000
m = (1 - 6 * e) ** 2
remainder = e / m * (
    6 * C30
    + Fraction(23, 10) * e * C21
    + Fraction(713, 3200) * e**2 * C12
    + Fraction(41, 6400) * e**3 * C03
)
final_bound = -48 + 2520 * e**2 + remainder
assert final_bound == Fraction(-3703371, 10240000)
assert final_bound < Fraction(-1, 10)

# For context only: solve the same conservative certificate for its limiting epsilon.
def cert_float(x):
    x = mp.mpf(x)
    rem = x / (1 - 6*x)**2 * (
        6*C30 + mp.mpf(23)/10*x*C21 + mp.mpf(713)/3200*x**2*C12 + mp.mpf(41)/6400*x**3*C03
    )
    return -48 + 2520*x**2 + rem

eps_root = mp.findroot(lambda x: cert_float(x) + mp.mpf('0.1'), (mp.mpf('0.0038'), mp.mpf('0.0041')))
q_root = mp.sqrt(eps_root / mp.mpf('0.01'))

payload = {
    "positive_roots_H4": [mp.nstr(x, 30) for x in roots4],
    "positive_roots_H8": [mp.nstr(x, 30) for x in roots8],
    "absolute_moments": {k: mp.nstr(v, 40) for k, v in moments.items()},
    "ceilings": ceilings,
    "epsilon_theorem_max": "1/256",
    "q_theorem_max": "5/8",
    "exact_bound_at_epsilon_1_over_256": str(final_bound),
    "decimal_bound_at_epsilon_1_over_256": float(final_bound),
    "conservative_certificate_epsilon_root": mp.nstr(eps_root, 30),
    "conservative_certificate_q_root": mp.nstr(q_root, 30),
}
(OUT / "h4_certificate.json").write_text(json.dumps(payload, indent=2))

print("Positive H4 roots:", *[mp.nstr(x, 18) for x in roots4])
print("Positive H8 roots:", *[mp.nstr(x, 18) for x in roots8])
for k, v in moments.items():
    print(f"{k:22s} = {mp.nstr(v, 24)} < {ceilings[k]}")
print("Exact F''/epsilon^2 upper bound at epsilon=1/256:", final_bound, float(final_bound))
print("Same conservative certificate reaches q approximately", mp.nstr(q_root, 16))
