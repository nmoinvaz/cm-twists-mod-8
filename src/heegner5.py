"""Law 58: (53) at p ≡ 1 mod 4 through E's own character twisted by (·/𝔭), against an Eisenstein sum of odd weight.

Let K, z_d, E, Λ and k = (p + 1)/2 be as in (53), with d = 7, 11, 19, 43, 67, 163, and let p ≡ 1 mod 4 split in K.
E's Hecke character is ψ((β)) = (β/√−d) β, of conductor √−d, with (·/√−d) the quadratic symbol mod √−d. As
(−1/𝔭) = 1, φ = ψ (·/𝔭) is a Hecke character of conductor √−d 𝔭 and weight 2, and mod 𝔭 it is (β/√−d) β^k, of odd
weight k. Let Λ = ωO_K and

    W(p) = (dp)^¼ |L(φ, 1)| / (π |η(z_d)|²),        S_k = Σ'_(β ∈ O_K) (β/√−d) (ωβ)^(−k).

Then W(p) is an integer, and

    (58) W(p)² ≡ −(−d)^((k−1)/2) S_k²   (mod p).

S_k is algebraic. With P_s = sω/√−d, s over the squares mod d, S_k = ∓2 (√−d)^(−k) Σ_s ℘^(k−2)(P_s)/(k − 1)!, and
℘^(k−2) = ℘' A(℘) for a polynomial A. The x-coordinates ℘(P_s) are the roots of a polynomial h over Q of degree
(d − 1)/2, and ℘'(P_s) = V(℘(P_s)) for a V over K, so the sum is a trace mod h, reduced at 𝔭. The script finds h and V
from the periods by PARI and checks V² ≡ 4℘³ − g₂℘ − g₃ mod h exactly.

L(φ, 1) = 0 exactly where p | S_k. v₂(W) ≥ 2 + c with c of (57): −1 at d = 7, 0 at 11, 19, 67 and 1 at 43, 163. Let
π_𝔭 be the generator of 𝔭 of trace a_p. Then v₂(W) = 2 + c exactly where π_𝔭³ ≡ −1 mod 4, at d = 7, and exactly where
also π_𝔭 ≢ ±1 mod 2, so where the 2-division cubic of (54) has no root, at d = 11, 19, 67. So L(φ, 1) ≠ 0 there.

|L(φ, 1)|² is L(1) of the twist E_γ of E over K by the γ = ±π_𝔭 for which the conductor is d²𝔭². With --sha the
script checks by PARI that W(p)² = 4 t Ш/|E_γ(K)_tors|², with t the Tamagawa product, as for U(p) in (53).

Controls: −(−d)^((k+1)/2) for −(−d)^((k−1)/2); the opposite sign; S_(k+2) for S_k.

usage: uv run --with numpy --with sympy --with cypari2 python laws/heegner5.py [--max 8000] [--jobs 4] [--sha 0]
"""

import argparse
import math
import multiprocessing
from collections import Counter
from fractions import Fraction

import numpy as np

from common import isprime
from heegner import CURVES
from heegner3 import ap, eta2, field, gen, roots

PREC = {7: 200, 11: 300, 19: 500, 43: 1200, 67: 800, 163: 2500}       # digits, enough for h and V
BASE = {7: -1, 11: 0, 19: 0, 67: 0, 43: 1, 163: 1}
TORS = {}


def torsion(d):
    """h and V of the √−d-torsion, as lists of Fractions, V's coefficients as (a, b) for a + b√−d"""
    import cypari2
    pari = cypari2.Pari()
    pari.allocatemem(2 * 10**9, silent=True)
    pari.set_real_precision(PREC[d])
    E = pari(f"ellinit({CURVES[d][0]})")
    sd = pari(f"sqrt(-{d})")
    lam = E.omega()[0]
    try:
        pari.ellwp(E, lam / sd)
    except cypari2.PariError:                                           # ω₁/√−d is a lattice point
        lam = E.omega()[1]
    us, vs = [], []
    for s in sorted({s * s % d for s in range(1, d)}):
        w = pari.ellwp(E, s * lam / sd, 1)
        us.append(w[0])
        vs.append(w[1])
    n = len(us)
    hx = pari(1)
    for u in us:
        hx *= pari("'u") - u
    tol = pari(10) ** (-PREC[d] // 2)
    assert all(abs(pari.imag(hx.polcoef(i))) < tol for i in range(n))
    h = [Fraction(str(pari.bestappr(pari.real(hx.polcoef(i)), pari(10) ** (PREC[d] // 2)))) for i in range(n + 1)]
    co = pari.matsolve(pari.matrix(n, n, [us[i] ** j for i in range(n) for j in range(n)]), pari.Col(vs))
    big = pari(10) ** (PREC[d] // 3)
    rat = lambda x: Fraction(str(pari.bestappr(x, big)))               # noqa: E731
    V = [(rat(pari.real(c)), rat(pari.imag(c) / pari.sqrt(d))) for c in co]
    hp = sum(pari(str(c)) * pari("'u") ** i for i, c in enumerate(h))
    w = pari(f"Mod(w, w^2 + {d})")
    Vp = sum((pari(str(a)) + pari(str(b)) * w) * pari("'u") ** i for i, (a, b) in enumerate(V))
    _, c4, c6 = CURVES[d]
    u = pari("'u")
    assert (Vp ** 2 - (4 * u ** 3 - pari(c4) / 12 * u - pari(c6) / 216)) % hp == 0, "V² ≠ 4℘³ − g₂℘ − g₃ mod h"
    return h, V


def lval(d, p, r):
    """L(φ, 1), φ((β)) = (β/𝔭)(β/√−d) β, 𝔭 = (p, z_d − r), with the third-cut distance"""
    z, b1, c, D = field(d)
    sq = math.sqrt(D * d * p)
    M = int(12 * sq) + 10
    leg = np.array([0] + [1 if pow(t, (p - 1) // 2, p) == 1 else -1 for t in range(1, p)])
    sym = np.array([0] + [1 if pow(t, (d - 1) // 2, d) == 1 else -1 for t in range(1, d)])
    half_d = (d + 1) // 2                                               # z_d ≡ 1/2 mod √−d
    an = np.zeros(M + 1, dtype=complex)
    for b in range(int(math.sqrt(4 * M / D)) + 3):
        disc = b1 * b1 * b * b - 4 * (c * b * b - M)
        if disc < 0:
            break
        a = np.arange(math.floor((-b1 * b - math.sqrt(disc)) / 2), math.ceil((-b1 * b + math.sqrt(disc)) / 2) + 1)
        if b == 0:
            a = a[a > 0]                                                 # one β per ±β
        n = a * a + b1 * a * b + c * b * b
        keep = (n > 0) & (n <= M)
        a, n = a[keep], n[keep]
        np.add.at(an, n, leg[(a + b * r) % p] * sym[(a + b * half_d) % d] * (a + b * z))
    nn = np.arange(1, M + 1)
    an = an[1:]

    def half(x):
        return (np.sum(an / nn * np.exp(-2 * np.pi * nn * x / sq)),
                np.sum(np.conj(an) / nn * np.exp(-2 * np.pi * nn / (x * sq))))
    a1, c1 = half(1.0)
    a2, c2 = half(1.25)
    w = (a1 - a2) / (c2 - c1)                                           # the root number, from two cuts
    a3, c3 = half(0.8)
    return a1 + w * c1, abs(a3 + w * c3 - a1 - w * c1)


def md(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def polmod(P, h, p):
    """P mod the monic h over F_p, coefficients low to high"""
    P = list(P)
    n = len(h) - 1
    for i in range(len(P) - 1, n - 1, -1):
        if P[i]:
            c = P[i]
            for j in range(n + 1):
                P[i - n + j] = (P[i - n + j] - c * h[j]) % p
    return P[:n]


def esum(d, p, s, k):
    """X = 2 Σ_s ℘^(k−2)(P_s)/(k − 1)! mod 𝔭, k odd, with √−d ≡ s; then S_k ≡ ∓ s^(−k) X"""
    h, V = TORS[d]
    _, c4, c6 = CURVES[d]
    g2, g3 = md(Fraction(c4, 12), p), md(Fraction(c6, 216), p)
    F = np.array([-g3 % p, -g2 % p, 0, 4], dtype=np.int64)              # ℘'² = F(℘)
    F1 = np.array([-g2 * pow(2, -1, p) % p, 0, 6], dtype=np.int64)       # ℘'' = F'(℘)/2
    A = np.array([0, 1], dtype=np.int64)                                # ℘^(2m) = A_m(℘), A_0(u) = u
    for _ in range((k - 3) // 2):
        A1 = np.arange(1, len(A)) * A[1:] % p
        A2 = np.arange(1, len(A1)) * A1[1:] % p if len(A1) > 1 else np.zeros(1, dtype=np.int64)
        t, u = np.convolve(A2, F) % p, np.convolve(A1, F1) % p
        A = (np.pad(t, (0, max(0, len(u) - len(t)))) + np.pad(u, (0, max(0, len(t) - len(u))))) % p
    R = [int(x) for x in np.arange(1, len(A)) * A[1:] % p]             # ℘^(2m+1) = ℘' A_m'(℘)
    hq = [md(x, p) for x in h]
    Vq = [(md(a, p) + md(b, p) * s) % p for a, b in V]
    W = polmod([int(x) for x in np.convolve(np.array(Vq, dtype=object), np.array(polmod(R, hq, p), dtype=object))],
               hq, p)
    n = len(hq) - 1
    e = [hq[n - i] * (-1) ** i % p for i in range(n + 1)]              # elementary symmetric functions of the roots
    ps = [n % p]                                                        # power sums, by Newton
    for j in range(1, n):
        t = (-1) ** (j - 1) * j * e[j] + sum((-1) ** (i - 1) * e[i] * ps[j - i] for i in range(1, j))
        ps.append(t % p)
    tr = sum(W[j] * ps[j] for j in range(n)) % p
    return 2 * tr * pow(math.factorial(k - 1) % p, -1, p) % p


def v2(n):
    return (n & -n).bit_length() - 1


def ring4(d, A, B):
    """(A + B z_d)³ mod 4, as (a, b)"""
    _, b1, c, _ = field(d)
    a, b = A % 4, B % 4
    x, y = 1, 0
    for _ in range(3):
        x, y = (x * a - c * y * b) % 4, (x * b + y * a + b1 * y * b) % 4  # z² = b₁z − c
    return x, y


def init(tors):
    TORS.update(tors)


def tally(job):
    d, p = job
    r = (-roots(d, p)[0]) % p                                          # z_d ≡ r mod 𝔭
    s = (2 * r - 1) % p                                                 # √−d mod 𝔭
    k = (p + 1) // 2
    L, chk = lval(d, p, r)
    Wf = (d * p) ** 0.25 * abs(L) / (math.pi * eta2(d))
    o = Counter()
    o["n"] += 1
    W = round(Wf)
    if abs(Wf - W) > 0.01 or (d * p) ** 0.25 * chk / (math.pi * eta2(d)) > 0.01:
        return d, o, 0.0                                                # beyond double precision
    o["res"] += 1
    X = esum(d, p, s, k)
    sq = W * W % p
    rhs = -pow(s, -k - 1, p) * X * X % p                                # −(−d)^((k−1)/2) S_k², as S_k² = (−d)^(−k) X²
    o["law"] += sq == rhs
    o["(−d)^((k+1)/2)"] += sq == rhs * (-d) % p
    o["sign"] += sq == -rhs % p
    X2 = esum(d, p, s, k + 2)
    o["S(k+2)"] += sq == -pow(s, -k - 3, p) * X2 * X2 % p
    o["zero"] += W == 0
    o["zero iff p | S"] += (W == 0) == (X == 0)
    if W:
        o["v2 ≥"] += v2(W) >= 2 + BASE[d]
    if d in (7, 11, 19, 67):
        A, B = gen(d, p, r)
        if 2 * A + field(d)[1] * B != ap(d, p):
            A, B = -A, -B
        rule = ring4(d, A, B) == (3, 0) and (d == 7 or B % 2 == 1)
        o["mod 4"] += (W != 0 and v2(W) == 2 + BASE[d]) == rule
    return d, o, abs(Wf - W)


def sha(d, top):
    """W(p)² against 4 t Ш/|E_γ(K)_tors|² for the twist of conductor d²𝔭², by PARI"""
    import cypari2
    pari = cypari2.Pari()
    pari.allocatemem(4 * 10**9, silent=True)
    pari.set_real_precision(38)                                         # torsion() leaves it high
    pari(f"K = nfinit(t^2 + {d})")
    _, c4, c6 = CURVES[d]
    cc = (d + 1) // 4
    ok = n = 0
    for p in primes(d, top, 13):
        r = (-roots(d, p)[0]) % p
        W = round((d * p) ** 0.25 * abs(lval(d, p, r)[0]) / (math.pi * eta2(d)))
        R = 2 * math.isqrt(p) + 2
        A, B = next((a, b) for b in range(1, R) for a in range(-R - b, R) if a * a + a * b + cc * b * b == p)
        for sg in (1, -1):
            try:
                pari(f"g = Mod({sg}*({A} + {B}*(1 + t)/2), t^2 + {d}); "
                     f"E = ellinit([0, 0, 0, -27*{c4}*g^2, -54*{c6}*g^3], K); gr = ellglobalred(E)")
                if int(pari("idealnorm(K, gr[1])")) != d * d * p * p:
                    continue
                S = float(pari("lfun(lfuncreate(E), 1) / ellbsd(E)"))
                rhs = 4 * int(pari("gr[3]")) * S / int(pari("elltors(E)[1]")) ** 2
            except cypari2.PariError:
                continue
            n += 1
            ok += abs(rhs - W * W) < 1e-6
    return ok, n


def primes(d, top, low=30):
    return [p for p in range(low, top) if p % 4 == 1 and isprime(p) and len(roots(d, p)) == 2]


def main():
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--max", type=int, default=8000)
    ap_.add_argument("--jobs", type=int, default=4)
    ap_.add_argument("--sha", type=int, default=0)
    args = ap_.parse_args()
    tors = {d: torsion(d) for d in CURVES}
    print("# h and V of the √−d-torsion found and checked exactly: degree "
          + ", ".join(f"{len(tors[d][0]) - 1} at d = {d}" for d in CURVES))
    jobs = sorted(((d, p) for d in CURVES for p in primes(d, args.max)), key=lambda t: -t[1])
    with multiprocessing.Pool(args.jobs, initializer=init, initargs=(tors,)) as pool:
        parts = pool.map(tally, jobs, chunksize=1)
    print(f"# primes 30 < p < {args.max:,}, p ≡ 1 mod 4, split in Q(√−d)")
    tot = Counter()
    for d in CURVES:
        c = Counter()
        fe = 0.0
        for dd, o, f in parts:
            if dd == d:
                c.update(o)
                fe = max(fe, f)
        tot.update({k: c[k] for k in ("res", "law")})
        rule = (f"; v₂(W) = {2 + BASE[d]} exactly where π_𝔭³ ≡ −1 mod 4"
                + ("" if d == 7 else " and π_𝔭 ≢ ±1 mod 2") + f" at {c['mod 4']} of {c['res']}"
                if d in (7, 11, 19, 67) else "")
        print(f"(58) d = {d}: {c['n']} p, W resolved in double precision at {c['res']} (within {fe:.0e} of an "
              f"integer); W² ≡ −(−d)^((k−1)/2) S_k² at {c['law']} of {c['res']}; controls (−d)^((k+1)/2) "
              f"{c['(−d)^((k+1)/2)']}, sign {c['sign']}, S_(k+2) {c['S(k+2)']}; W = 0 at {c['zero']}, "
              f"exactly where p | S_k at {c['zero iff p | S']}; v₂(W) ≥ {2 + BASE[d]} at {c['v2 ≥']} of "
              f"{c['res'] - c['zero']}{rule}")
    print(f"(58) in all: the law at {tot['law']} of {tot['res']} (d, p)")
    if args.sha:
        for d in (7, 11, 19, 43):
            ok, n = sha(d, args.sha)
            print(f"(58) d = {d}: W² = 4 t Ш/|E_γ(K)_tors|² at {ok} of {n} p ≡ 1 mod 4 below {args.sha:,}, by PARI")


if __name__ == "__main__":
    main()
