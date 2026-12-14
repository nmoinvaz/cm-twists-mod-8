"""Time to show rank 0 for E_γ at one prime p, against the size of p.

At d = 11, primes where f has three roots and the spin equals ν_d, and at d = 43, primes where g has no root, so that
Sel₂(E_γ/K) = 0 by Theorem A and rank 0 follows. Methods, ours first:
  - the law: (65)'s spin with ν_d from results/nu.json, or (64)'s root count of g, in Python and in C (src/c/law.c);
  - the 2-descent by local conditions of selmer.py;
  - Denis Simon's 2-descent over number fields, ell.gp as SageMath ships it, stopped after --cap seconds;
  - the L-series sum of heegner.py, which gives U(p), to --lmax digits, and in C (src/c/lseries.c) to --cmax.
Each time excludes the setup of the fields, done once per d. The law and the descent take the median of five runs.
With --reuse, Simon's times and the L-series come from the last results/bench.json where p is the same.
Writes results/bench.json for graph.py. Build the C programs first with make -C src/c.

usage: uv run --with numpy --with sympy --with cypari2 python src/bench.py [--cap 600] [--jobs 4] [--reuse]
"""

import argparse
import json
import multiprocessing
import os
import random
import statistics
import subprocess
import time

ROOT = os.path.join(os.path.dirname(__file__), "..")
DIGITS = (4, 6, 8, 10, 12, 16, 20, 30, 50, 100)
G43 = [-1, -2, 0, 0, 1]                                                  # x⁴ − 2x − 1, low to high
BUILD = os.path.join(ROOT, "build")
RUNS = 5


def median_time(f, *a):
    """the median time of RUNS calls of f, and its last result"""
    ts = []
    for _ in range(RUNS):
        t, res = f(*a)
        ts.append(t)
    return statistics.median(ts), res


def pick(F, D, seed):
    """a D-digit prime p ≡ 3 mod 4 split in K where the law gives Sel₂ = 0"""
    from quartic import nroots
    pari = F_pari()
    d = F.d
    rng = random.Random(seed)
    while True:
        p = int(pari.nextprime(rng.randrange(10 ** (D - 1), 10 ** D)))
        if p % 4 != 3 or pari.kronecker(-d, p) != 1 or p >= 10 ** D:
            continue
        if len(pari.polrootsmod(F.f, p)) != 3:
            continue
        if d == 43 and nroots(G43, p) != 0:
            continue
        if F.selmer(p) == 0:
            return p


def law(d, p, F, nu):
    """(64): g has no root mod p; (65): the spin at a prime of L of degree 1 over p equals ν_d"""
    from quartic import nroots
    pari = F_pari()
    t = time.perf_counter()
    if d == 43:
        ok = nroots(G43, p) == 0
    else:
        L = F.L
        P = next(P for P in pari.idealprimedec(L, p) if int(P[3]) == 1)
        w = pari.lift(pari.nfbasistoalg(L, pari.bnfisprincipal(L, P, 1)[1]))
        e = pari.nfmodpr(L, F.sigma(w), pari.nfmodprinit(L, P))
        spin = 1 if e ** ((p - 1) // 2) == 1 else -1
        ok = spin == nu["".join(map(str, F.c2(w)[1:]))]
    return time.perf_counter() - t, ok


def F_pari():
    import selmer
    return selmer.pari


def descent(F, p):
    t = time.perf_counter()
    s = F.selmer(p)
    return time.perf_counter() - t, s == 0


def omega(d, p):
    """r with ω ≡ r mod 𝔭, a root of x² − x + (d + 1)/4 mod p"""
    pari = F_pari()
    return int(pari.lift(pari.polrootsmod(pari(f"x^2 - x + {(d + 1) // 4}"), p)[0]))


def lseries(d, p):
    from heegner import lval
    r = omega(d, p)
    t = time.perf_counter()
    lval(d, p, r)
    return time.perf_counter() - t


def lseries_c(d, p):
    out = subprocess.run([os.path.join(BUILD, "lseries"), str(d), str(p), str(omega(d, p))], capture_output=True,
                         text=True, check=True).stdout.split()
    return float(out[3])


def law_c(d, ps):
    """the C law at each p: whether it gives Sel₂ = 0, and the median time"""
    out = subprocess.run([os.path.join(BUILD, "law"), str(d), os.path.join(ROOT, "results", "nu.json")]
                         + [str(p) for p in ps], capture_output=True, text=True, check=True).stdout
    return {int(p): (ok == "1", float(us) * 1e-6) for p, ok, us in (line.split() for line in out.splitlines())}


def simon(args):
    """Simon's bnfellrank on E_γ in a fresh process, stopped after cap seconds"""
    d, p, cap, path = args
    import selmer
    from cysignals.alarm import AlarmInterrupt, alarm, cancel_alarm
    pari = selmer.pari
    F = selmer.Field(d)
    for f in ("ell.gp", "qfsolve.gp", "resultant3.gp"):
        pari(f'read("{os.path.abspath(os.path.join(path, f))}")')
    pari("DEBUGLEVEL_ell = 0; LIM1 = 2; LIM3 = 4; LIMTRIV = 2; MAXPROB = 20; LIMBIGPRIME = 30")
    pari("default(realprecision, 400)")
    pari(f"bnfK = bnfinit(y^2 + {d}, 1)")
    pi, g, r, s = F.twist(p)
    gy = pari.subst(pari.lift(pari.Mod(g, F.Kpol)), "t", pari("(1 + y)/2"))
    pari(f"g = Mod({gy}, y^2 + {d}); ell = [0, 0, 0, -27*{F.c4}*g^2, -54*{F.c6}*g^3]")
    t = time.perf_counter()
    try:
        alarm(cap)
        res = pari("bnfellrank(bnfK, ell)")
        cancel_alarm()
        return d, p, time.perf_counter() - t, int(res[1])
    except AlarmInterrupt:
        return d, p, time.perf_counter() - t, None
    except Exception as e:  # noqa: BLE001
        cancel_alarm()
        return d, p, time.perf_counter() - t, str(e)[:80]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cap", type=int, default=600)
    ap.add_argument("--lmax", type=int, default=12)
    ap.add_argument("--cmax", type=int, default=14)
    ap.add_argument("--reuse", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--simon", default=os.path.join(ROOT, "simon"))
    ap.add_argument("--digits", default=",".join(map(str, DIGITS)))
    args = ap.parse_args()
    import selmer
    digits = [int(x) for x in args.digits.split(",")]
    nu = json.load(open(os.path.join(ROOT, "results", "nu.json")))
    out = os.path.join(ROOT, "results", "bench.json")
    old = {}
    if args.reuse and os.path.exists(out):
        prev = json.load(open(out))
        if prev["cap"] == args.cap:
            old = {(r["d"], r["p"]): r for r in prev["rows"]}
    rows = []
    for d in (11, 43):
        F = selmer.Field(d)
        F.selmer(pick(F, 4, 0))                                          # fills the cache of 2-adic images
        ps = [pick(F, D, D) for D in digits]
        lc = law_c(d, ps)
        for D, p in zip(digits, ps):
            tl, ok = median_time(law, d, p, F, nu.get(str(d), {}))
            td, okd = median_time(descent, F, p)
            okc, tc = lc[p]
            assert ok and okd and okc, (d, p)
            row = {"d": d, "digits": D, "p": str(p), "law": tl, "law_c": tc, "descent": td}
            prev = old.get((d, str(p)), {})
            for k in ("lseries", "lseries_c", "simon", "simon_rank"):
                if k in prev:
                    row[k] = prev[k]
            if D <= args.lmax and "lseries" not in row:
                row["lseries"] = lseries(d, p)
            if D <= args.cmax and "lseries_c" not in row:
                row["lseries_c"] = lseries_c(d, p)
            rows.append(row)
            print(f"d = {d}, {D} digits: law {tl * 1e3:.3f} ms, in C {tc * 1e3:.3f} ms, descent {td * 1e3:.1f} ms"
                  + (f", L-series {row['lseries']:.2f} s" if "lseries" in row else "")
                  + (f", in C {row['lseries_c']:.2f} s" if "lseries_c" in row else ""), flush=True)
    todo = [r for r in rows if "simon" not in r]
    ctx = multiprocessing.get_context("spawn")
    with ctx.Pool(args.jobs, maxtasksperchild=1) as pool:
        res = pool.map(simon, [(r["d"], int(r["p"]), args.cap, args.simon) for r in todo], chunksize=1)
    for r, (d, p, t, s) in zip(todo, res):
        r["simon"] = t
        r["simon_rank"] = s
        what = "stopped at the cap" if s is None else f"Sel₂ rank {s}" if isinstance(s, int) else f"failed: {s}"
        print(f"d = {d}, {r['digits']} digits: Simon {t:.1f} s, {what}", flush=True)
    json.dump({"cap": args.cap, "lmax": args.lmax, "cmax": args.cmax, "runs": RUNS, "rows": rows}, open(out, "w"),
              indent=1)


if __name__ == "__main__":
    main()
