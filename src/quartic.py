"""Law 64: the next power of 2 in U(p), from an S4 quartic, at d = 43 and 163.

With d, E, p, 𝔭 and U(p) = p^¼ |L(φ, 1)| / (π |η(ω)|²) as in lvalue.py, let F = Q(θ) be the cubic field of the
2-division cubic f of (54), of discriminant −4d, and υ the unit of F of norm 1 that generates its units up to sign.
Let g be the minimal polynomial of √υ₁ + √υ₂ + √υ₃ over the conjugates of υ, with signs whose product is 1. Then g is
an S4 quartic with cubic resolvent F and quadratic subfield K, and after polredabs

    d = 43:   g = x⁴ − 2x − 1           of discriminant −2⁴·43
    d = 163:  g = x⁴ − 2x² − 2x − 2     of discriminant −2⁴·163

As p splits in K, g has 0, 1 or 4 roots mod p, and

    (64) U(p) ≡ 4 (mod 8) if g has no root mod p,   8 | U(p) if it has four

With one root, f has none, and 4 | U(p) by (54). So L(φ, 1) ≠ 0 wherever g has no root mod p, a quarter of the
primes. theta-laws also gives a line of (64) at p ≡ 1 mod 4, for W(p) of (58); it is not proven, and this script
leaves it out.

g has four roots exactly where 𝔭 splits completely in M = K(E[2], √υ₁, √υ₂, √υ₃), of group A4 over K: where f has
three roots ρ_i mod p and υ(ρ_i) is a square mod p at each. M is not abelian over K, so no class of λ mod a power
of 2 gives (64), as none gives the next power of 2 at d = 11, 19, 67 in (54).

At d = 11, 19, 67 the same construction gives quartics of discriminant −2⁸·d, and they say nothing.

The script computes U(p) by the L-series of lvalue.py, at one prime over each p below --max, and g from F by PARI.

Controls: the quartic of the other field, 43 ↔ 163; the fields 11, 19, 67 with their own quartics.

Theorem A of PROOF.md proves that, where f has three roots, g has no root mod p exactly where Sel₂(E_γ/K) = 0, and
Theorem B that this is where U(p) ≡ 4 mod 8. So (64) is proven.

usage: uv run --with numpy --with cypari2 python src/quartic.py [--max 300000] [--jobs 4]
"""

import argparse
import itertools
import multiprocessing
from collections import Counter

import cypari2

from lvalue import CURVES, primes, uval, v2

FIELDS = (43, 163, 11, 19, 67)
OTHER = {43: 163, 163: 43}


def quartic(pari, d):
    """g of the docstring, low coefficient first, by polredabs, and υ as coefficients in θ"""
    _, c4, c6 = CURVES[d]
    f = pari(f"x^3 - 27*{c4}*x - 54*{c6}")
    bnf = pari.bnfinit(f, 1)
    ups = pari.nfbasistoalg(bnf, bnf.bnf_get_fu()[0]).lift()
    if pari.norm(pari.Mod(ups, f)) == -1:
        ups = -ups
    sq = [pari.sqrt(pari.subst(ups, "x", t)) for t in pari.polroots(f)]                 # √υ₁, √υ₂, √υ₃
    if abs(sq[0] * sq[1] * sq[2] - 1) > 1e-30:
        sq[2] = -sq[2]
    g = pari(1)
    for s in itertools.product((1, -1), repeat=3):
        if s[0] * s[1] * s[2] == 1:
            g *= pari("x") - sum(a * b for a, b in zip(s, sq))
    g = pari.polredabs(pari.round(pari.real(g)))
    return [int(c) for c in pari.Vec(g)][::-1], [str(pari.polcoef(ups, i)) for i in range(3)]


def mulmod(a, b, g, p):
    """a b mod (g, p), coefficients from x⁰ up, g monic"""
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = (out[i + j] + x * y) % p
    n = len(g) - 1
    for k in range(len(out) - 1, n - 1, -1):
        c = out[k]
        if c:
            for i in range(n + 1):
                out[k - n + i] = (out[k - n + i] - c * g[i]) % p
    return out[:n]


def trim(a):
    while a and a[-1] == 0:
        a = a[:-1]
    return a


def polrem(a, b, p):
    """a mod b over F_p, b without a zero lead"""
    a, inv = list(a), pow(b[-1], -1, p)
    while len(a) >= len(b):
        c, s = a[-1] * inv % p, len(a) - len(b)
        for i, y in enumerate(b):
            a[s + i] = (a[s + i] - c * y) % p
        a = trim(a)
    return a


def nroots(g, p):
    """the number of roots mod p of the monic g, by the degree of gcd(g, x^p − x)"""
    h, b, e = [1], [0, 1], p
    while e:
        if e & 1:
            h = mulmod(h, b, g, p)
        b = mulmod(b, b, g, p)
        e >>= 1
    h = h + [0] * (2 - len(h))
    h[1] = (h[1] - 1) % p
    a, b = trim([x % p for x in g]), trim(h)
    while b:
        a, b = b, polrem(a, b, p)
    return len(a) - 1


def init(quartics, upsilons):
    global QUARTIC, UPSILON, PARI
    QUARTIC, UPSILON, PARI = quartics, upsilons, cypari2.Pari()


def job(job):
    d, p = job
    r = next(x for x in range(p) if (x * x - x + (d + 1) // 4) % p == 0)
    U = uval(d, p, r)
    lev = "zero" if U == 0 else ("4 mod 8" if v2(U) == 2 else ("8 |" if v2(U) >= 3 else "2 mod 4"))
    c = Counter()
    c["n"] += 1
    n = nroots(QUARTIC[d], p)
    c[n, lev] += 1
    c[n] += 1
    if d in OTHER:
        c["ctrl", nroots(QUARTIC[OTHER[d]], p), lev] += 1
    _, c4, c6 = CURVES[d]
    rhos = [int(PARI.lift(x)) for x in PARI.polrootsmod(PARI(f"x^3 - 27*{c4}*x - 54*{c6}"), p)]   # f mod p
    if rhos:
        ups = PARI(UPSILON[d])
        square = all(pow(int(PARI.lift(PARI.Mod(PARI.subst(ups, "x", rho), p))), (p - 1) // 2, p) == 1 for rho in rhos)
        c["M"] += (n == 4) == square
    else:
        c["M"] += n == 1
    return d, c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=300000)
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    pari = cypari2.Pari()
    quartics, upsilons = {}, {}
    for d in FIELDS:
        quartics[d], ups = quartic(pari, d)
        upsilons[d] = " + ".join(f"({c})*x^{i}" for i, c in enumerate(ups))
    jobs = sorted(((d, p) for d in FIELDS for p in primes(d, args.max)), key=lambda j: -j[1])
    with multiprocessing.Pool(args.jobs, initializer=init, initargs=(quartics, upsilons)) as pool:
        parts = pool.map(job, jobs, chunksize=8)
    print(f"# p < {args.max:,}, p ≡ 3 mod 4 split in K; g the quartic of the unit of F of norm 1")
    for d in FIELDS:
        c = Counter()
        for dd, o in parts:
            if dd == d:
                c.update(o)
        g = str(pari(f"Pol({quartics[d][::-1]})")).replace("*", "")
        line = (f"(64) d = {d}, g = {g}: {c['n']} p; g with 0 roots at {c[0]}, U ≡ 4 mod 8 at {c[0, '4 mod 8']}; "
                f"4 roots at {c[4]}, 8 | U at {c[4, '8 |'] + c[4, 'zero']} (U = 0 at {c[4, 'zero']}); "
                f"1 root at {c[1]}, U ≡ 4 mod 8 at {c[1, '4 mod 8']}; 2 roots at {c[2]}; "
                f"4 roots ⇔ υ a square at the three roots of f at {c['M']}")
        if d in OTHER:
            n0 = sum(v for k, v in c.items() if isinstance(k, tuple) and k[:2] == ("ctrl", 0))
            n4 = sum(v for k, v in c.items() if isinstance(k, tuple) and k[:2] == ("ctrl", 4))
            line += (f"; control, g of {OTHER[d]}: 0 roots at {n0}, U ≡ 4 mod 8 at {c['ctrl', 0, '4 mod 8']}; "
                     f"4 roots at {n4}, 8 | U at {c['ctrl', 4, '8 |'] + c['ctrl', 4, 'zero']}")
        print(line)


if __name__ == "__main__":
    main()
