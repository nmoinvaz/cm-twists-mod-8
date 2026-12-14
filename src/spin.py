"""Law 65: U(p) mod 8 at d = 11, 19, 67, where f has three roots mod p, is a spin.

With d, E, p, 𝔭 and U(p) as in theta-laws (53) and f as in (54), let d = 11, 19 or 67 and let f have three roots mod
p, so that 4 | U(p). Let L = K(E[2]), σ a generator of Gal(L/K), 𝔓 a prime of L over 𝔭 and ϖ a generator of 𝔓.
Then

    (65) U(p) ≡ 4 (mod 8)   exactly where   (σϖ/𝔓) = ν_d(ϖ)

with ν_d(ϖ) a sign read from ϖ mod 4. Theorem A of PROOF.md proves that (σϖ/𝔓) = ν_d(ϖ) exactly where Sel₂(E_γ/K) = 0,
and computes ν_d by the finite check of check.py, which this script reruns at start: no parameter is fitted. Theorem B
proves Sel₂(E_γ/K) = 0 exactly where U(p) ≡ 4 mod 8 at these primes, so (65) is proven, and this script checks it.

The script computes U(p) by the L-series, as theta-laws heegner.py does, at one prime over each p below --max, and
tests (65) at all eight generators of 𝔓 up to squares of units.

Controls: the spin alone, (σϖ/𝔓) = 1; the other spin, (σ²ϖ/𝔓) = ν_d(ϖ).

usage: uv run --with numpy --with cypari2 python src/spin.py [--max 300000] [--jobs 4]
"""

import argparse
import math
import multiprocessing
from collections import Counter

import check
import phi
from heegner import eta2, lval, primes
from phi import pari

FIELDS = (11, 19, 67)


def nu_table(P):
    """ν_d by the class of ϖ in L_𝔔^×/□: the spin with Sel₂ = 0, by Theorem A's finite check"""
    tab = {}
    for c, x in check.reps(P.F).items():
        if int(pari.norm(pari.Mod(x, P.F.h))) % 4 == 3:
            a, b = P.three(x, 1), P.three(x, -1)
            assert sorted((a, b)) == [0, 2]
            tab[c] = 1 if a == 0 else -1
    return tab


def init():
    global PH, NU
    PH = {d: phi.Phi(d) for d in FIELDS}
    NU = {d: nu_table(PH[d]) for d in FIELDS}


def legendre(e, p):
    return 1 if e ** ((p - 1) // 2) == 1 else -1


def job(job):
    d, p = job
    F = PH[d].F
    L, h = F.L, F.h
    pi, g, r, s = F.twist(p)
    piL = F.KtoL(pi)
    Ps = [P for P in pari.idealprimedec(L, p) if int(pari.nfeltval(L, piL, P)) > 0]
    if len(Ps) != 3:
        return None
    m = pari.nfmodprinit(L, Ps[0])
    w = pari.lift(pari.nfbasistoalg(L, pari.bnfisprincipal(L, Ps[0], 1)[1]))
    out = []
    for mask in range(8):
        x = w
        for i, u in enumerate(F.units):
            if mask >> i & 1:
                x = pari.lift(pari.Mod(x * u, h))
        c = tuple(F.c2(x)[1:])
        out.append((NU[d][c], legendre(pari.nfmodpr(L, F.sigma(x), m), p),
                    legendre(pari.nfmodpr(L, F.sigma(x, 2), m), p)))
    U = round(p ** 0.25 * abs(lval(d, p, r)[0]) / (math.pi * eta2(d)))
    return d, p, U, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=300000)
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    jobs = sorted(((d, p) for d in FIELDS for p in primes(d, args.max)), key=lambda j: -j[1])
    with multiprocessing.Pool(args.jobs, initializer=init) as pool:
        rows = [x for x in pool.map(job, jobs, chunksize=8) if x]
    print(f"# p < {args.max:,}, p ≡ 3 mod 4 split in K with f of three roots mod p; ν_d from Theorem A, not fitted")
    for d in FIELDS:
        c = Counter()
        for _, p, U, gens in (x for x in rows if x[0] == d):
            low = U % 8 == 4
            nu, s, s2 = gens[0]
            c["n"] += 1
            c["4 mod 8"] += U != 0 and low
            c["zero"] += U == 0
            c["same"] += len({(a == b) for a, b, _ in gens}) == 1
            if U == 0:
                c["zero, spin ≠ ν"] += s != nu
                continue
            c["law"] += (s == nu) == low
            c["spin alone"] += (s == 1) == low
            c["other spin"] += (s2 == nu) == low
        n = c["n"] - c["zero"]
        print(f"(65) d = {d}: {c['n']} p, U ≡ 4 mod 8 at {c['4 mod 8']}, U = 0 at {c['zero']} (spin ≠ ν at "
              f"{c['zero, spin ≠ ν']}); (σϖ/𝔓) = ν_d(ϖ) exactly where U ≡ 4 mod 8 at {c['law']} of {n}; the eight "
              f"generators agree at {c['same']} of {c['n']}; controls, the spin alone {c['spin alone']}, the other "
              f"spin {c['other spin']}")


if __name__ == "__main__":
    main()
