"""The inputs of Theorem B, checked at every prime below --max: what the BSD formula of Burungale and Flach needs
to read U(p)² = 4t·|Ш| for the twist E_γ.

For each p ≡ 3 mod 4 split in K, p > 3, at d = 11, 19, 43, 67, 163, and the twist E_γ of selmer.py:
  - the minimal discriminant of E_γ is 𝔭⁶, its conductor 𝔭², its reduction at 𝔭 of type I0*;
  - its Tamagawa number at 𝔭 is t = 1 + #roots of f mod p;
  - E_γ(K) has no torsion;
  - the period Ω(E_γ) = 2·Area(Λ)/√d of the Néron lattice Λ equals 4π²|η(ω)|⁴/√p, ω = (1 + √−d)/2;
  - where U(p) ≠ 0, |Ш| = U²/4t is a perfect square, as Cassels's pairing requires;
  - below --lmax, PARI's L(E_γ/K, 1) equals |L(φ, 1)|² for φ((β)) = (β/𝔭)β, as heegner.lval sums it.

usage: uv run --with numpy --with sympy --with cypari2 python src/bsd.py [--max 300000] [--lmax 150] [--jobs 4]
"""

import argparse
import math
import multiprocessing
from collections import Counter

import selmer
from heegner import eta2, lval, primes

pari = selmer.pari
FIELDS = (11, 19, 67, 43, 163)


def check(F, p, lmax):
    d, K = F.d, F.K
    pi, g, r, s = F.twist(p)
    E = pari.ellinit([0, 0, 0, -27 * F.c4 * g ** 2, -54 * F.c6 * g ** 3], K)
    Em = pari.ellminimalmodel(E)
    P = next(P for P in pari.idealprimedec(K, p) if int(pari.nfeltval(K, pi, P)) > 0)
    out = {}
    fa = pari.idealfactor(K, Em.disc())
    out["disc 𝔭⁶"] = len(fa[0]) == 1 and fa[0][0] == P and int(fa[1][0]) == 6
    out["conductor 𝔭²"] = pari.ellglobalred(Em)[0] == pari.idealpow(K, P, 2)
    loc = pari.elllocalred(Em, P)
    out["I0*"] = int(loc[1]) == -1
    t = 1 + len(pari.polrootsmod(F.f, p))
    out["t = 1 + #roots"] = int(loc[3]) == t
    out["no torsion"] = int(pari.elltors(Em)[0]) == 1
    # the Néron lattice at the complex place t ↦ ω
    w = pari(f"(1 + sqrt(-{d}))/2")
    Ec = pari.ellinit([pari.subst(pari.lift(pari.Mod(a, F.Kpol)), "t", w) for a in Em[:5]])
    w1, w2 = Ec.omega()
    omega = 2 * abs(pari.imag(pari.conj(w1) * w2)) / pari.sqrt(d)
    pred = 4 * pari.Pi() ** 2 * abs(pari.eta(w, 1)) ** 4 / pari.sqrt(p)
    out["Ω = 4π²|η|⁴/√p"] = abs(omega / pred - 1) < pari("1e-30")
    Lphi = abs(lval(d, p, r)[0])
    U = round(p ** 0.25 * Lphi / (math.pi * eta2(d)))
    if U:
        sha, rem = divmod(U * U, 4 * t)
        out["|Ш| = U²/4t a square"] = rem == 0 and math.isqrt(sha) ** 2 == sha
    if p < lmax:
        Lk = float(pari.lfun(pari.lfuncreate(E), 1))
        out["L(E/K, 1) = |L(φ, 1)|²"] = abs(Lk - Lphi ** 2) < 1e-8 * max(1, Lphi ** 2)
    return out


def init():
    global FS
    pari.set_real_precision(60)
    FS = {d: selmer.Field(d) for d in FIELDS}


def job(job):
    d, p, lmax = job
    try:
        return d, check(FS[d], p, lmax)
    except Exception as e:
        return d, {f"error {type(e).__name__}": False}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=300000)
    ap.add_argument("--lmax", type=int, default=150)
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    jobs = sorted(((d, p, args.lmax) for d in FIELDS for p in primes(d, args.max)), key=lambda j: -j[1])
    with multiprocessing.Pool(args.jobs, initializer=init) as pool:
        rows = pool.map(job, jobs, chunksize=8)
    print(f"# p < {args.max:,}, p ≡ 3 mod 4 split in K, p > 3; L-values compared below {args.lmax}")
    for d in FIELDS:
        ok, n = Counter(), Counter()
        for _, out in (x for x in rows if x[0] == d):
            for k, v in out.items():
                n[k] += 1
                ok[k] += v
        print(f"d = {d}: " + "; ".join(f"{k} at {ok[k]} of {n[k]}" for k in n))


if __name__ == "__main__":
    main()
