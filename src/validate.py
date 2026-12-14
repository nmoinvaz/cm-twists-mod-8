"""Lemma 3 and part 2 of Theorem B at every prime below --max.

For each p ≡ 3 mod 4 split in K at d = 11, 19, 43, 67, 163 it computes U(p) by the L-series as heegner.py does,
dim Sel₂(E_γ/K) by the descent of selmer.py, and Φ of phi.py from the class of ϖ at 2 and the spin. It checks
Φ = dim Sel₂, which is Lemma 3, and Theorem B: Sel₂ = 0 exactly where 2 v₂(U) = 2 + v₂(t), t = 1 + #roots of f
mod p, the least valuation U(p)² = 4t·|Ш| allows. Where U = 0 it counts the Selmer ranks, none of which may be 0.

usage: uv run --with numpy --with sympy --with cypari2 python src/validate.py [--max 300000] [--jobs 4]
"""

import argparse
import math
import multiprocessing
from collections import Counter

import phi
from heegner import eta2, lval, primes
from phi import pari

FIELDS = (11, 19, 67, 43, 163)


def v2(n):
    return 99 if n == 0 else (n & -n).bit_length() - 1


def init():
    global PH
    PH = {d: phi.Phi(d) for d in FIELDS}


def job(job):
    d, p = job
    P = PH[d]
    F = P.F
    pi, g, r, s = F.twist(p)
    piL = F.KtoL(pi)
    Ps = [Q for Q in pari.idealprimedec(F.L, p) if int(pari.nfeltval(F.L, piL, Q)) > 0]
    if len(Ps) == 3:
        w = pari.lift(pari.nfbasistoalg(F.L, pari.bnfisprincipal(F.L, Ps[0], 1)[1]))
        e = pari.nfmodpr(F.L, F.sigma(w), pari.nfmodprinit(F.L, Ps[0]))
        ph = P.three(w, 1 if e ** ((p - 1) // 2) == 1 else -1)
    else:
        ph = P.none(pi)
    U = round(p ** 0.25 * abs(lval(d, p, r)[0]) / (math.pi * eta2(d)))
    return d, p, 3 if len(Ps) == 3 else 0, U, F.selmer(p), ph


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=300000)
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    jobs = sorted(((d, p) for d in FIELDS for p in primes(d, args.max)), key=lambda j: -j[1])
    with multiprocessing.Pool(args.jobs, initializer=init) as pool:
        rows = pool.map(job, jobs, chunksize=8)
    print(f"# p < {args.max:,}, p ≡ 3 mod 4 split in K; Sel₂ by selmer.py, Φ by phi.py, U(p) by the L-series")
    for d in FIELDS:
        c = Counter()
        for _, p, nr, U, sel, ph in (x for x in rows if x[0] == d):
            c["n"] += 1
            c["Φ"] += ph == sel
            if U == 0:
                c[(nr, "U = 0", sel)] += 1
                c["U = 0"] += 1
                c["B0"] += sel != 0
                continue
            c["U ≠ 0"] += 1
            c["B"] += (sel == 0) == (2 * v2(U) == 2 + v2(1 + nr))
            c[(nr, f"v₂(U) = {v2(U)}" if v2(U) < 4 else "v₂(U) ≥ 4", sel)] += 1
        cells = "; ".join(f"{k[0]} roots, {k[1]}, dim Sel₂ = {k[2]}: {c[k]}"
                          for k in sorted((k for k in c if isinstance(k, tuple)), key=str))
        print(f"d = {d}: {c['n']} p; Φ = dim Sel₂ at {c['Φ']}; Theorem B, Sel₂ = 0 exactly where v₂(U) is least, "
              f"at {c['B']} of {c['U ≠ 0']} with U ≠ 0, and Sel₂ ≠ 0 at {c['B0']} of {c['U = 0']} with U = 0; {cells}")


if __name__ == "__main__":
    main()
