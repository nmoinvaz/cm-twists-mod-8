"""Theorem A: the finite check that proves it, given the reductions of PROOF.md.

For each field it checks:
  - E_γ has good reduction at the primes over 3 and d, from E and E_(±√−d), whose unit twists keep it;
  - β₀ = s₀√−d(θ − σθ) is a square at every prime of L over 3 and d, for one sign s₀;
  - exactly one sign of γ = ±√−d·λ gives good reduction at 2, for every class of λ mod 8 with N(λ) ≡ 3 mod 4;
  - Φ(c, s), dim Sel₂(E_γ/K) as a function of the class c of ϖ in L_𝔔^×/□ and the spin s, at all 64 classes with
    N(ϖ) ≡ 3 mod 4 and both spins, and its no-root analogue at all classes of λ mod 8.

It writes ν_d, the spin that gives Sel₂ = 0, by class, to results/nu.json.

usage: uv run --with numpy --with cypari2 python src/check.py > results/check.txt
"""

import itertools
import json
import os
import random
from collections import Counter

import phi
from phi import pari

FIELDS = (11, 19, 67, 43, 163)
OUT = os.path.join(os.path.dirname(__file__), "..", "results", "nu.json")


def class_reps(F):
    """one element of O_L for each of the 128 classes of 𝔔-units in L_𝔔^×/L_𝔔^×², by unit_class"""
    rng = random.Random(5)
    out = {}
    while len(out) < 128:
        x = pari.lift(pari.nfbasistoalg(F.L, pari.Col([rng.randint(-3, 3) for _ in range(6)])))
        if x != 0 and int(pari.nfeltval(F.L, x, F.Q)) == 0:
            out.setdefault(F.unit_class(x), x)
    return out


def reduction(F):
    """Kodaira symbols of E and E_(±√−d) at the primes of K over 3 and d"""
    out = {}
    for name, gam in (("E", pari(1)), ("E_√−d", pari("2*t - 1")), ("E_−√−d", pari("1 - 2*t"))):
        E = F.curve(pari.Mod(gam, F.Kpol))
        for q in (3, F.d):
            for P in pari.idealprimedec(F.K, q):
                out[(name, q, str(P[1]))] = int(pari.elllocalred(E, P)[0])
    return out


def upsilon(F):
    """υ, the unit of Q(θ) of norm 1 that generates its units up to sign, in L"""
    fz = pari.subst(F.f, "x", pari("z"))
    bF = pari.bnfinit(fz, 1)
    u = pari.lift(pari.nfbasistoalg(bF, bF.bnf_get_fu()[0]))
    if pari.norm(pari.Mod(u, fz)) == -1:
        u = -u
    return pari.lift(pari.Mod(pari.subst(u, "z", F.theta), F.Lpol))


def main():
    nu = {}
    print("# Theorem A, the finite check; c is the class of ϖ in L_𝔔^×/□, s the spin (σϖ/𝔓)")
    for d in FIELDS:
        P = phi.Phi(d)
        F = P.F
        red = reduction(F)
        good3d = all(v == 0 for (name, q, _), v in red.items() if name != "E" or q == 3)
        R = class_reps(F)
        tab = {c: (P.three(x, 1), P.three(x, -1)) for c, x in sorted(R.items())   # (Φ(c, +1), Φ(c, −1))
               if int(pari.norm(pari.Mod(x, F.Lpol))) % 4 == 3}
        kinds = Counter(tab.values())
        none = Counter()
        for a, b in itertools.product(range(8), repeat=2):
            lam = pari(f"{a} + {b}*t")
            if int(pari.norm(pari.Mod(lam, F.Kpol))) % 4 == 3:
                none[P.none(lam)] += 1
        line = (f"d = {d}: E at 3 and E_(±√−d) at 3 and {d} good: {good3d}; β₀ a square over 3 and {d} with "
                f"s₀ = {P.s0:+d}; exactly one sign of γ good at 2 at every λ tried ({len(F.good2)} classes of γ met); "
                f"f with no root, dim Sel₂ at the {sum(none.values())} classes of λ mod 8: {dict(none)}; "
                f"three roots, (dim at s = +1, dim at s = −1) at the {len(tab)} classes c: {dict(kinds)}")
        if d in (43, 163):
            u = upsilon(F)
            agree = sum((v[0] == 0) == (not all(phi.hilbert(F, u, xj) == 1 for xj in
                                                (R[c], F.sigma(R[c]), F.sigma(R[c], 2))))
                        for c, v in tab.items())
            indep = all((v[0] == 0) == (v[1] == 0) for v in tab.values())
            line += (f"; Sel₂ = 0 for both spins or neither: {indep}; Sel₂ = 0 exactly where the conjugates of υ are "
                     f"not all squares at 𝔓 (g with no root mod p), at {agree} of {len(tab)}")
        else:
            one = all(sorted(v) == [0, 2] for v in tab.values())
            bid4 = pari.idealstar(F.L, 4, 1)                              # ϖ mod 4
            ev4 = [i for i, cy in enumerate(bid4.bid_get_cyc()) if int(cy) % 2 == 0]
            by4 = {}
            for c in tab:
                k4 = tuple(int(pari.ideallog(F.L, R[c], bid4)[i]) % 2 for i in ev4)
                by4.setdefault(k4, set()).add(tab[c])
            line += (f"; exactly one spin gives Sel₂ = 0, the other (Z/2)², at every class: {one}; ν_d depends only "
                     f"on ϖ mod 4, one value on each of the {len(by4)} classes mod 4: "
                     f"{all(len(v) == 1 for v in by4.values())}")
            nu[d] = {"".join(map(str, c)): (1 if v[0] == 0 else -1) for c, v in tab.items()}
        print(line, flush=True)
    json.dump(nu, open(OUT, "w"), indent=0)


if __name__ == "__main__":
    main()
