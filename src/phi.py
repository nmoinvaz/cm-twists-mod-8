"""Sel₂(E_γ/K) as a function Φ of 2-adic data and the spin, by Hilbert reciprocity.

Three roots: generators −1, ε₁, ε₂, π₂, ϖ, σϖ, σ²ϖ of the S-units of L mod squares, π = N(ϖ), γ = ±√−d·π with good
reduction at 2. Every Legendre symbol at a prime over 𝔭 of a generator or of a conjugate of β₀ = s₀√−d(θ − σθ) is a
2-adic Hilbert symbol (·, ϖ)_𝔔, except the spin s = (σϖ/𝔓) itself; (σ²ϖ/𝔓) = s·(ϖ, σϖ)_𝔔. So dim Sel₂ = Φ(c, s)
with c the class of ϖ in L_𝔔^×/□.

No root: generators −1, ε₁, ε₂, π₂, π; the symbols at 𝔭 are those of norms, (−1/p) = −1 and (2/p), so dim Sel₂ is a
function of the class of π mod 8.
"""
import itertools
import sys

import selmer
from selmer import F2rank, pari, tomask


def hilb(F, a, b):
    return int(pari.nfhilbert(F.L, a, b, F.Q))


def bit(sym):
    return 0 if sym == 1 else 1


class Phi:
    def __init__(self, d):
        self.F = F = selmer.Field(d)
        L, h = F.L, F.h
        self.sd = F.KtoL(2 * pari("t") - 1)
        dth = F.th - F.sigma(F.th)
        self.s0 = next(s for s in (1, -1) if self.locsq(F.mulL(s * self.sd, dth)))
        self.b0 = F.mulL(self.s0 * self.sd, dth)
        self.fixed = F.units + [F.pi2]
        self.fixnorm = []
        for x in self.fixed:
            nm = F.mulL(F.mulL(x, F.sigma(x)), F.sigma(x, 2))
            a = int(pari.nfeltval(L, nm, F.Q)) // 3
            u = pari.lift(pari.Mod(nm, h) / pari.Mod(2, h) ** a)
            assert u in (1, -1)
            self.fixnorm.append([int(u == -1), a % 2, 0])
        self.fixc2 = [F.c2(x) for x in self.fixed]
        self.good = {}

    def locsq(self, b):
        """b a square at every prime of L over 3 and over d"""
        F = self.F
        for q in (3, F.d):
            for P in pari.idealprimedec(F.L, q):
                v = int(pari.nfeltval(F.L, b, P))
                if v % 2:
                    return False
                unif = pari.lift(pari.nfbasistoalg(F.L, P[1]))
                if int(pari.nfeltval(F.L, unif, P)) != 1:
                    unif = pari.lift(pari.nfbasistoalg(F.L, pari.idealtwoelt(F.L, P)[1]))
                assert int(pari.nfeltval(F.L, unif, P)) == 1
                u = pari.lift(pari.Mod(b, F.h) * pari.Mod(unif, F.h) ** (-v))
                r = pari.nfmodpr(F.L, u, pari.nfmodprinit(F.L, P))
                if r ** ((int(P[0]) ** int(P[3]) - 1) // 2) != 1:
                    return False
        return True

    def gamma(self, pi):
        """the sign s with E_γ good at 2, γ = s√−d·π, by the class of γ in K_2^×/□"""
        F = self.F
        out = []
        for s in (1, -1):
            g = pari.lift(pari.Mod(s * (2 * pari("t") - 1) * pi, F.Kpol))
            key = tuple(F.k2(g))
            if key not in self.good:
                E = pari.ellinit([0, 0, 0, -27 * F.c4 * g ** 2, -54 * F.c6 * g ** 3], F.K)
                self.good[key] = int(pari.elllocalred(E, F.Q2K)[0]) == 0
            if self.good[key]:
                out.append((s, g))
        assert len(out) == 1, "not exactly one sign with good reduction at 2"
        return out[0]

    def three(self, x, s):
        """dim Sel₂ for ϖ in the class of x and spin s"""
        F = self.F
        xs = [x, F.sigma(x), F.sigma(x, 2)]
        piK = F.mulL(F.mulL(xs[0], xs[1]), xs[2])
        pi = self.toK(piK)
        sg, g = self.gamma(pi)
        h12 = hilb(F, xs[0], xs[1])
        sp = s * h12                                     # (σ²ϖ/𝔓)
        def sym(i, j):
            """(x_i/𝔓_j) for i ≠ j: s if i − j ≡ 1 mod 3, else s'"""
            if i == j:
                return s * sp                            # unit part of ϖ_j/π at 𝔓_j
            return s if (i - j) % 3 == 1 else sp
        cols = []
        for k, u in enumerate(self.fixed):
            col = self.fixnorm[k] + self.fixc2[k]
            for j in range(3):
                col += [0, bit(hilb(F, u, xs[j]))]
            cols.append(col)
        for i in range(3):
            col = [0, 0, 1] + F.c2(xs[i])
            for j in range(3):
                col += [int(i == j), bit(sym(i, j))]
            cols.append(col)
        def leg_beta(i, j):
            """(s_γ√−d(ρ_i − ρ_j)/𝔓_j) = (β_ij/𝔓₁), β_ij = s_γ√−d(σ^(1−i)θ − σ^(1−j)θ)"""
            a = (1 - i) % 3
            e = (i - j) % 3
            if e == 1:                                   # σ^a(θ − σθ)
                sign, conj = 1, a
            else:                                        # σ^a(θ − σ²θ) = −σ^{a+2}(θ − σθ)
                sign, conj = -1, (a + 2) % 3
            tot = sg * self.s0 * sign                    # β_ij = tot · σ^conj(β₀)
            leg_sign = 1 if tot == 1 else -1             # (−1/p) = −1
            return leg_sign * hilb(F, F.sigma(self.b0, conj), xs[0])
        imp = []
        for i in range(2):
            bits = []
            for j in range(3):
                if j == i:
                    o = [leg_beta(i + 1, k + 1) for k in range(3) if k != i]
                    bits += [0, bit(o[0] * o[1])]
                else:
                    bits += [1, bit(leg_beta(i + 1, j + 1))]
            imp.append(tomask(bits))
        im2 = F.image2(g)
        return kernel_dim(cols, im2, imp, 6)

    def none(self, pi):
        """dim Sel₂ when f has no root mod p, for π in K"""
        F = self.F
        sg, g = self.gamma(pi)
        p8 = int(pari.lift(pari.norm(pari.Mod(pi, F.Kpol)))) % 8
        cols = []
        for k, u in enumerate(self.fixed):
            nm = self.fixnorm[k]
            sym = 1
            if nm[0]:
                sym *= -1                                # (−1/p) = −1
            if nm[1]:
                sym *= 1 if p8 in (1, 7) else -1         # (2/p)
            cols.append(nm + self.fixc2[k] + [0, bit(sym)])
        piL = F.KtoL(pi)
        cols.append([0, 0, 1] + F.c2(piL) + [1, 0])
        return kernel_dim(cols, F.image2(g), [], 2)

    def toK(self, a):
        """an element of L lying in K, as c₀ + c₁·t"""
        F = self.F
        M = pari.matconcat([pari.nfalgtobasis(F.L, 1), pari.nfalgtobasis(F.L, F.w)])
        sol = pari.matinverseimage(M, pari.nfalgtobasis(F.L, a))
        assert len(sol) == 2
        return sol[0] + sol[1] * pari("t")


def kernel_dim(cols, im2, imp, nloc):
    n = len(cols)
    rows = []
    for i in range(len(cols[0])):
        row = 0
        for j, c in enumerate(cols):
            row |= (c[i] % 2) << j
        if 3 <= i < 11:
            for k, b in enumerate(im2):
                row |= ((b >> (i - 3)) & 1) << (n + k)
        if i >= 11:
            for k, b in enumerate(imp):
                row |= ((b >> (i - 11)) & 1) << (n + 2 + k)
        rows.append(row)
    ncols = n + 2 + len(imp)
    return ncols - F2rank(rows, ncols)


if __name__ == "__main__":
    P = Phi(int(sys.argv[1]))
    print(P.s0, list(itertools.islice(P.good.items(), 3)))
