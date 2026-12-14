"""Law 56: the weight 2j + 2 central values of Hecke's family (β/𝔭) β^(2j+1), from Maass–Shimura derivatives at CM.

Let K = Q(√−d) with d = 2, 7, 11, 19, 43, 67 or 163, z_d = √−2 or (1 + √−d)/2, and p ≡ 3 mod 4 a prime that splits
in K (p ≡ 3 mod 8 at d = 2), with 𝔭 = (π_𝔭) over p. Let φ_j((β)) = (β/𝔭) β^(2j+1), of conductor 𝔭 and weight 2j + 2,
so that φ₀ is the φ of (53) and (55). Let π_𝔭 have trace a_p, the trace of Frobenius at p of the curve E of (53),
or of (55) at d = 2, and let k = (p + 1)/2. Then

    X_j(p) = j! p^((2j+1)/4) |L(φ_j, j + 1)| / (π^(j+1) |η(z_d)|^(4j+2))

is an integer at d ≠ 2, and

    Q_j(p) = j! π̄_𝔭^j L(φ_j, j + 1) / (π^j |η(z_d)|^(4j) L(φ₀, 1))

is a rational number, ±X_j/U with U = X₀ of (53). With δ the derivation of Q[G₂*, G₄, G₆] given by

    δG₂* = G₂*²/4 − 5G₄/4,   δG₄ = G₂* G₄ − 7G₆/2,   δG₆ = 3G₂* G₆/2 − 15G₄²/7,

so that δ^j G_k is the value at the lattice of E of the Maass–Shimura derivative of G_k, up to (k)_j/(−4A)^j,

    (56) Q_j(p) G_k ≡ (−8ε a_p)^j δ^j G_k   (mod p),   ε = sgn c₆,

with G₄ = c₄/720, G₆ = c₆/30240 and G₂* = κ_d G₆/G₄, κ_d = 7 E₂*(z_d) E₄(z_d) / (2 E₆(z_d)) ∈ Q. ε = 1 at d = 7 and −1
at the others. At j = 0 the line is empty, and squared it gives X_j² ≡ 64^j a_p^(2j) (−d)^(−k/2) (δ^j G_k)², which with
(53) holds at every p, U = 0 included. So X_j = 0 forces p | δ^j G_k.

The script computes the L-values by an approximate functional equation, checked at a third cut, G_k's jet in
(G₄, G₆) mod p from the ℘ recursion, and δ^j G_k from it, at every p below --max.

Controls: ε flipped (odd j); without a_p^j; G₂* = 0, which leaves Serre's derivative; e_(k+2j) for δ^j G_k.

usage: uv run --with numpy --with sympy python laws/heegner3.py [--max 4000] [--j 3] [--jobs 4]
"""

import argparse
import math
import multiprocessing
from collections import Counter
from fractions import Fraction

import numpy as np
import sympy as sp

from common import isprime, legendre
from heegner import CURVES, eis

FIELDS = dict(CURVES)
FIELDS[2] = ([0, 1, 0, -3, 1], 160, -1792)

x, y, S = sp.symbols("x y S")
F = sp.Function("F")(x, y)


def field(d):
    """(z_d as complex, the norm form's middle and last coefficients, |disc|)"""
    if d == 2:
        return complex(0, math.sqrt(2)), 0, 2, 8
    return complex(0.5, math.sqrt(d) / 2), 1, (d + 1) // 4, d


def qeis(d):
    """E₂*, E₄, E₆ at z_d by q-series"""
    z = field(d)[0]
    q = np.exp(2j * np.pi * z)
    n = np.arange(1, 40)
    qn = q ** n
    sig = lambda e: np.array([sum(t ** e for t in range(1, m + 1) if m % t == 0) for m in n])  # noqa: E731
    E2 = 1 - 24 * np.sum(sig(1) * qn)
    E4 = 1 + 240 * np.sum(sig(3) * qn)
    E6 = 1 - 504 * np.sum(sig(5) * qn)
    return E2 - 3 / (np.pi * z.imag), E4, E6


KAPPA = {2: Fraction(5, 4), 7: Fraction(5, 6), 11: Fraction(16, 11), 19: Fraction(112, 57), 43: Fraction(320, 129),
       67: Fraction(16720, 6231), 163: Fraction(38632640, 12979527)}                # by PARI, to 60 digits


def kappa(d):
    """κ_d = G₂* G₄/G₆ at z_d, checked against the q-series"""
    E2s, E4, E6 = qeis(d)
    assert abs(3.5 * E2s * E4 / E6 - float(KAPPA[d])) < 1e-12
    return KAPPA[d]


def eta2(d):
    """|η(z_d)|²"""
    z = field(d)[0]
    q = np.exp(2j * np.pi * z)
    return abs(np.exp(2j * np.pi * z / 24) * np.prod(1 - q ** np.arange(1, 40))) ** 2


def lvals(d, p, r, J):
    """L(φ_j, j + 1) for j ≤ J, φ_j((β)) = (β/𝔭) β^(2j+1), 𝔭 = (p, z_d − r), with each one's third-cut distance"""
    z, b1, c, D = field(d)
    sq = math.sqrt(D * p)
    M = int((12 + 4 * J) * sq) + 10
    rows = []
    for b in range(int(math.sqrt(4 * M / D)) + 3):
        disc = b1 * b1 * b * b - 4 * (c * b * b - M)                     # a² + b₁ab + cb² ≤ M
        if disc < 0:
            break
        lo, hi = math.floor((-b1 * b - math.sqrt(disc)) / 2), math.ceil((-b1 * b + math.sqrt(disc)) / 2)
        a = np.arange(lo, hi + 1)
        if b == 0:
            a = a[a > 0]                                                 # one β per ±β
        n = a * a + b1 * a * b + c * b * b
        keep = (n > 0) & (n <= M)
        a, n = a[keep], n[keep]
        chi = np.array([legendre(int(t), p) for t in (a + b * r) % p])
        rows.append((n, chi, a + b * z))
    n_all = np.arange(1, M + 1, dtype=float)
    out, err = [], []
    for j in range(J + 1):
        an = np.zeros(M + 1, dtype=complex)
        for n, chi, beta in rows:
            np.add.at(an, n, chi * beta ** (2 * j + 1))
        an = an[1:]
        cc = j + 1

        def G(t):
            s, u = np.zeros_like(t), np.ones_like(t)
            for i in range(cc):
                s += u
                u = u * t / (i + 1)
            return np.exp(-t) * s

        def half(xc):
            return (np.sum(an / n_all ** cc * G(2 * np.pi * n_all * xc / sq)),
                    np.sum(np.conj(an) / n_all ** cc * G(2 * np.pi * n_all / (xc * sq))))
        a1, c1 = half(1.0)
        a2, c2 = half(1.25)
        w = (a1 - a2) / (c2 - c1)                                       # the root number, from two cuts
        a3, c3 = half(0.8)
        L = a1 + w * c1
        out.append(L)
        err.append(abs(a3 + w * c3 - L))
    return out, err


def D(e, s0=True):
    dS = (S**2 / 4 - sp.Rational(5, 4) * x) if s0 else 0
    return sp.diff(e, S) * dS + sp.diff(e, x) * (S * x - sp.Rational(7, 2) * y) \
        + sp.diff(e, y) * (sp.Rational(3, 2) * S * y - sp.Rational(15, 7) * x**2)


def expr(j):
    """δ^j F as {(a, b): Poly in S, x, y}, over the partials ∂x^a ∂y^b F"""
    e = F
    for _ in range(j):
        e = sp.expand(D(e))
    out = {}
    for t in sp.Add.make_args(e):
        coef, der = sp.Integer(1), None
        for f in sp.Mul.make_args(t):
            if f.has(F):
                der = f
            else:
                coef *= f
        ab = (0, 0)
        if isinstance(der, sp.Derivative):
            ab = (sum(c for v, c in der.variable_count if v == x), sum(c for v, c in der.variable_count if v == y))
        out[ab] = out.get(ab, 0) + coef
    return {ab: sp.Poly(v, S, x, y).terms() for ab, v in out.items()}


def jet(p, k, J, c4, c6):
    """{(a, b): ∂x^a ∂y^b G_k / (a! b!)} mod p at x = G₄ = c₄/720, y = G₆ = c₆/30240, by ℘ = z⁻² + Σ c_n z^(2n)"""
    mons = [(a, t - a) for t in range(J + 1) for a in range(t + 1)]
    idx = {m: i for i, m in enumerate(mons)}
    pairs = [(idx[u], idx[v], idx[(u[0] + v[0], u[1] + v[1])]) for u in mons for v in mons
             if sum(u) + sum(v) <= J]
    inv = lambda t: pow(int(t) % p, -1, p)                              # noqa: E731
    n0 = k // 2 - 1
    c = np.zeros((max(n0, 2) + 1, len(mons)), dtype=np.int64)
    g4, g6 = c4 * inv(720) % p, c6 * inv(30240) % p
    c[1, 0], c[2, 0] = 3 * g4 % p, 5 * g6 % p                          # c₁ = 3G₄, c₂ = 5G₆
    if J:
        c[1, idx[(1, 0)]], c[2, idx[(0, 1)]] = 3, 5
    for n in range(3, n0 + 1):
        acc = np.zeros(len(mons), dtype=np.int64)
        for iu, iv, iw in pairs:
            acc[iw] = (acc[iw] + int(np.dot(c[1:n - 1, iu], c[n - 2:0:-1, iv]) % p)) % p
        c[n] = 3 * acc % p * inv((2 * n + 3) * (n - 2)) % p
    g = c[n0] * inv(2 * n0 + 1) % p
    return {m: int(g[idx[m]]) for m in mons}, g4, g6


def deriv(p, jt, g4, g6, s, ex):
    """δ^j G_k mod p from the jet, at G₂* = s"""
    tot = 0
    for (a, b), terms in ex.items():
        val = 0
        for (es, e4, e6), cf in terms:
            cf = sp.Rational(cf)
            val += int(cf.p) * pow(int(cf.q), -1, p) * pow(s, es, p) * pow(g4, e4, p) * pow(g6, e6, p)
        tot += val % p * math.factorial(a) * math.factorial(b) * jt[(a, b)]
    return tot % p


EXPR = {}


def init(J):
    for j in range(J + 1):
        EXPR[j] = expr(j)
    for d in FIELDS:
        kappa(d)


def roots(d, p):
    z, b1, c, D = field(d)
    return [t for t in range(p) if (t * t + b1 * t + c) % p == 0]     # z_d ≡ −t, so the roots of t² + b₁t + c


def gen(d, p, r):
    """(A, B) with N(A + B z_d) = p and A + B r ≡ 0 mod p"""
    z, b1, c, D = field(d)
    for B in range(1, math.isqrt(4 * p // D) + 2):
        for A in range(-2 * math.isqrt(p) - B * b1, 2 * math.isqrt(p) + 2):
            if A * A + b1 * A * B + c * B * B == p and (A + B * r) % p == 0:
                return A, B


def ap(d, p):
    """a_p of E, by counting points on y² = x³ − 27c₄x − 54c₆"""
    _, c4, c6 = FIELDS[d]
    t = np.arange(p, dtype=np.int64)
    f = (t * t % p * t - 27 * c4 % p * t - 54 * c6) % p
    ls = np.array([0] + [legendre(int(v), p) for v in range(1, p)])
    return -int(np.sum(ls[f]))


def tally(job):
    d, p, J = job
    if not EXPR:
        init(J)
    _, c4, c6 = FIELDS[d]
    z, b1, c, Dk = field(d)
    k = (p + 1) // 2
    a = ap(d, p)
    eps = 1 if c6 > 0 else -1
    r = (-roots(d, p)[0]) % p                                          # z_d ≡ r mod 𝔭
    A, B = gen(d, p, r)
    if (2 * A + b1 * B) != a:
        A, B = -A, -B
    pib = A + B * complex(z.real, -z.imag)
    L, err = lvals(d, p, r, J)
    E2 = eta2(d)
    jt, g4, g6 = jet(p, k, J, c4, c6)
    rr = KAPPA[d]
    s = rr.numerator * g6 * pow(rr.denominator * g4, -1, p) % p
    P = [deriv(p, jt, g4, g6, s, EXPR[j]) for j in range(J + 1)]
    P0 = [deriv(p, jt, g4, g6, 0, EXPR[j]) for j in range(J + 1)]
    ek = P[0]
    out = Counter()
    out["n"] += 1
    out["err"] = max(e / max(abs(v), 1e-300) for e, v in zip(err, L) if abs(v) > 1e-8)
    base = p ** 0.25 * abs(L[0]) / (math.pi * E2)                      # U, or √2 n(p) at d = 2
    U = round(base / math.sqrt(2)) if d == 2 else round(base)
    for j in range(1, J + 1):
        X = math.factorial(j) * p ** ((2 * j + 1) / 4) * abs(L[j]) / (math.pi ** (j + 1) * E2 ** (2 * j + 1))
        Xn = X / math.sqrt(2) if d == 2 else X
        out["xn", j] += 1
        if X * (err[j] / max(abs(L[j]), 1e-300) + 1e-15) > 0.05 or abs(Xn - round(Xn)) > 0.05:
            continue                                                    # beyond double precision
        out["xres", j] += 1
        out["xerr", j] = max(out["xerr", j], abs(Xn - round(Xn)))
        Xi = round(Xn)
        lhs2 = Xi * Xi * pow(-d, k // 2, p) % p                        # X_j² (−d)^(k/2)
        rhs2 = pow(64 * a * a, j, p) * P[j] * P[j] % p
        if d != 2:
            out["sq", j] += lhs2 == rhs2
            out["sqn", j] += 1
            out["zero", j] += Xi == 0
            out["zero both", j] += Xi == 0 and P[j] == 0
        if U == 0:
            continue
        q = math.factorial(j) * L[j] / L[0] * pib ** j / (math.pi ** j * E2 ** (2 * j))
        Xs = round(q.real * U)
        if max(abs(q.real * U - Xs), abs(q.imag * U)) > 0.05 or abs(Xs) != Xi:
            continue
        out["qerr", j] = max(out["qerr", j], abs(q.real * U - Xs), abs(q.imag * U))
        lhs = Xs * pow(U, -1, p) * ek % p
        ok = lambda e, v: lhs == pow(e, j, p) * v % p                    # noqa: E731
        out["m", j] += 1
        out["law", j] += ok(-8 * eps * a, P[j])
        out["ε flipped", j] += ok(8 * eps * a, P[j])
        out["no a_p", j] += ok(-8 * eps, P[j])
        out["G2* = 0", j] += ok(-8 * eps * a, P0[j])
        try:
            out["e(k+2j)", j] += ok(-8 * eps * a, eis(p, k + 2 * j, c4, c6))
        except ValueError:                                              # p | 2n + 1 at the top of the recursion
            pass
    return d, out


def primes(d, top):
    z, b1, c, D = field(d)
    m = 8 if d == 2 else 4
    return [p for p in range(11, top) if p % m == 3 and isprime(p) and roots(d, p) and p != d]


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--max", type=int, default=4000)
    ap_.add_argument("--j", type=int, default=3)
    ap_.add_argument("--jobs", type=int, default=4)
    args = ap_.parse_args()
    init(args.j)
    jobs = sorted(((d, p, args.j) for d in FIELDS for p in primes(d, args.max)), key=lambda t: -t[1])
    with multiprocessing.Pool(args.jobs, initializer=init, initargs=(args.j,)) as pool:
        parts = pool.map(tally, jobs, chunksize=1)
    print(f"# primes p ≡ 3 mod 4 split in Q(√−d) below {args.max:,} (p ≡ 3 mod 8 at d = 2), j ≤ {args.j}")
    print("# κ_d = G₂* G₄/G₆: " + ", ".join(f"{d}: {KAPPA[d]}" for d in sorted(FIELDS)))
    for d in sorted(FIELDS):
        c = Counter()
        err = 0.0
        for dd, o in parts:
            if dd == d:
                err = max(err, o.pop("err"))
                for key, v in o.items():
                    c[key] = max(c[key], v) if isinstance(key, tuple) and key[0] in ("xerr", "qerr") else c[key] + v
        line = [f"(56) d = {d}: {c['n']} p, L within {err:.0e}"]
        for j in range(1, args.j + 1):
            t = f"j = {j}: Q_j G_k ≡ (−8ε a_p)^j δ^j G_k at {c['law', j]} of {c['m', j]}"
            if c["xres", j] < c["xn", j]:
                t += f" (X_j resolved in double precision at {c['xres', j]} of {c['xn', j]} p)"
            t += "; controls " + (f"ε flipped {c['ε flipped', j]}, " if j % 2 else "") + \
                f"no a_p {c['no a_p', j]}, G₂* = 0 {c['G2* = 0', j]}, e_(k+2j) {c['e(k+2j)', j]}"
            if d != 2:
                t += (f"; X_j² ≡ 64^j a_p^(2j) (−d)^(−k/2) (δ^j G_k)² at {c['sq', j]} of {c['sqn', j]}, X_j = 0 at "
                      f"{c['zero', j]} (δ^j G_k ≡ 0 there at {c['zero both', j]})")
            t += f"; X_j within {c['xerr', j]:.0e} of an integer, Q_j U within {c['qerr', j]:.0e}"
            line.append(t)
        print("\n    ".join(line))


if __name__ == "__main__":
    main()
