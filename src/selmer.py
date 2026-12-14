"""2-Selmer group of E_γ over K = Q(√−d) by local conditions, as the kernel of a matrix over F_2.

E_γ: y² = x³ − 27c₄γ²x − 54c₆γ³, γ = ±√−d·π with π = A + Bω a generator of 𝔭 and the sign that gives good
reduction at 2. L = K(θ), θ a root of f = x³ − 27c₄x − 54c₆, has class number 1, units ±1, ε₁, ε₂, and one prime 𝔔
over 2 with e = 3. E_γ has good reduction outside 𝔭, so Sel₂ lies in the S-units of L mod squares for S = {𝔔} and the
primes over 𝔭, with norm a square in K, and its conditions are at 𝔔 and over 𝔭.
"""
import sys

import cypari2

from heegner import CURVES

pari = cypari2.Pari()
pari.allocatemem(2 * 10 ** 9, silent=True)


def F2rank(rows, ncols):
    """rank over F_2 of a list of int bitmasks"""
    basis = []
    for r in rows:
        for b in basis:
            r = min(r, r ^ b)
        if r:
            basis.append(r)
    return len(basis)


def tomask(bits):
    return sum(int(b) % 2 << i for i, b in enumerate(bits))


class Field:
    def __init__(self, d):
        self.d = d
        _, c4, c6 = CURVES[d]
        self.c4, self.c6 = c4, c6
        cc = (d + 1) // 4
        self.cc = cc
        self.Kpol = pari(f"t^2 - t + {cc}")
        self.K = pari.bnfinit(self.Kpol, 1)
        self.f = pari(f"x^3 - 27*{c4}*x - 54*{c6}")
        h = pari.subst(pari.polredabs(pari.rnfequation(pari.nfinit(self.Kpol), self.f)), "x", pari("y"))
        self.h = h
        self.L = pari.bnfinit(h, 1)
        assert int(self.L.bnf_get_no()) == 1
        self.w = pari.lift(pari.nfroots(self.L, pari(f"x^2 - x + {cc}"))[0])
        self.th = pari.lift(pari.nfroots(self.L, self.f)[0])
        y = pari("y")
        self.sig = next(a for a in pari.nfgaloisconj(self.L)
                        if pari.Mod(pari.subst(self.w, "y", a) - self.w, h) == 0 and a != y)
        self.units = [pari(-1)] + [pari.lift(pari.nfbasistoalg(self.L, u)) for u in self.L.bnf_get_fu()]
        self.Q = pari.idealprimedec(self.L, 2)[0]
        assert int(self.Q[2]) == 3 and int(self.Q[3]) == 2
        self.pi2 = pari.lift(pari.nfbasistoalg(self.L, pari.bnfisprincipal(self.L, self.Q, 1)[1]))
        self.bid = pari.idealstar(self.L, pari.idealpow(self.L, self.Q, 7), 1)
        self.even = [i for i, c in enumerate(self.bid.bid_get_cyc()) if int(c) % 2 == 0]
        assert len(self.even) == 7
        self.Q2K = pari.idealprimedec(self.K, 2)[0]
        self.bidK = pari.idealstar(self.K, 8, 1)
        self.evenK = [i for i, c in enumerate(self.bidK.bid_get_cyc()) if int(c) % 2 == 0]
        assert len(self.evenK) == 3
        self.im2 = {}
        self.good2 = {}

    # elements of K are polynomials in t, of L polynomials in y
    def KtoL(self, a):
        return pari.lift(pari.Mod(pari.subst(pari.lift(a), "t", self.w), self.h))

    def mulL(self, a, b):
        return pari.lift(pari.Mod(a * b, self.h))

    def sigma(self, a, k=1):
        for _ in range(k):
            a = pari.lift(pari.Mod(pari.subst(a, "y", self.sig), self.h))
        return a

    def c2(self, a):
        """class of a in L_𝔔^×/□ as 8 bits: valuation, then the unit part mod 𝔔^7"""
        v = int(pari.nfeltval(self.L, a, self.Q))
        u = pari.lift(pari.Mod(a * pari.Mod(self.pi2, self.h) ** (-v), self.h))
        lg = pari.ideallog(self.L, u, self.bid)
        return [v % 2] + [int(lg[i]) % 2 for i in self.even]

    def k2(self, b):
        """class of b ∈ K^× in K_2^×/□ as 4 bits"""
        v = int(pari.nfeltval(self.K, b, self.Q2K))
        u = pari.lift(pari.Mod(b, self.Kpol) / 2 ** v)
        lg = pari.ideallog(self.K, u, self.bidK)
        return [v % 2] + [int(lg[i]) % 2 for i in self.evenK]

    def image2(self, g):
        """image of E_γ(K_2) in L_𝔔^×/□, a 2-dimensional subspace, from points with x = (a + bω)/4^k"""
        key = tuple(self.k2(g))
        if key in self.im2:
            return self.im2[key]
        a4 = pari.lift(pari.Mod(-27 * self.c4 * g ** 2, self.Kpol))
        a6 = pari.lift(pari.Mod(-54 * self.c6 * g ** 3, self.Kpol))
        gL = self.KtoL(g)
        span = []
        t = pari("t")
        for k in range(4):
            for a in range(-12, 13):
                for b in range(-12, 13):
                    x = (a + b * t) / pari(4) ** k
                    Fx = pari.lift(pari.Mod(x ** 3 + a4 * x + a6, self.Kpol))
                    if Fx == 0 or not all(c == 0 for c in self.k2(Fx)):
                        continue
                    m = tomask(self.c2(self.KtoL(x) - self.mulL(gL, self.th)))
                    if F2rank(span + [m], 8) > len(span):
                        span.append(m)
                    if len(span) == 2:
                        self.im2[key] = span
                        return span
        raise RuntimeError(f"image at 2 has dimension {len(span)}")

    def twist(self, p):
        """π, γ and ω mod 𝔭, with the sign of γ that gives E_γ good reduction at 2, which depends only on the class
        of γ in K_2^×/□"""
        A, B = (int(x) for x in pari(f"qfbsolve(Qfb(1, 1, {self.cc}), {p})"))
        pi = pari(f"{A} + {B}*t")
        r = -A * pow(B, -1, p) % p
        assert (r * r - r + self.cc) % p == 0
        for s in (1, -1):
            g = pari.lift(pari.Mod(s * (2 * pari("t") - 1) * pi, self.Kpol))
            key = tuple(self.k2(g))
            if key not in self.good2:
                E = pari.ellinit([0, 0, 0, -27 * self.c4 * g ** 2, -54 * self.c6 * g ** 3], self.K)
                self.good2[key] = int(pari.elllocalred(E, self.Q2K)[0]) == 0
            if self.good2[key]:
                return pi, g, r, s
        raise ValueError("no twist with good reduction at 2")

    def selmer(self, p, detail=False):
        pi, g, r, s = self.twist(p)
        L, h = self.L, self.h
        piL = self.KtoL(pi)
        Ps = [P for P in pari.idealprimedec(L, p) if int(pari.nfeltval(L, piL, P)) > 0]
        three = len(Ps) == 3
        if three:
            w0 = pari.lift(pari.nfbasistoalg(L, pari.bnfisprincipal(L, Ps[0], 1)[1]))
            gens = self.units + [self.pi2, w0, self.sigma(w0), self.sigma(w0, 2)]
        else:
            assert len(Ps) == 1
            gens = self.units + [self.pi2, piL]
        cols = []
        for x in gens:
            nm = self.mulL(self.mulL(x, self.sigma(x)), self.sigma(x, 2))
            a = int(pari.nfeltval(L, nm, self.Q)) // 3
            b = int(pari.nfeltval(L, nm, Ps[0]))
            u = pari.lift(pari.Mod(nm, h) / (pari.Mod(2, h) ** a * pari.Mod(piL, h) ** b))
            assert u in (1, -1)
            col = [int(u == -1), a % 2, b % 2] + self.c2(x)
            if three:
                for P in Ps:
                    v = int(pari.nfeltval(L, x, P))
                    m = pari.nfmodprinit(L, P)
                    e = pari.nfmodpr(L, pari.lift(pari.Mod(x, h) * pari.Mod(piL, h) ** (-v)), m)
                    col += [v % 2, int(e ** ((p - 1) // 2) != 1)]
            else:
                v = int(pari.nfeltval(L, x, Ps[0]))
                y0 = pari.lift(pari.Mod(x, h) * pari.Mod(piL, h) ** (-v))
                n0 = self.mulL(self.mulL(y0, self.sigma(y0)), self.sigma(y0, 2))
                m = pari.nfmodprinit(L, Ps[0])
                e = pari.nfmodpr(L, n0, m)
                col += [v % 2, int(e ** ((p - 1) // 2) != 1)]
            cols.append(col)
        im2 = self.image2(g)
        if three:
            rts = []
            for P in Ps:
                c = next(int(pari.lift(z)) for z in pari.polrootsmod(h, p)
                         if int(pari.nfeltval(L, pari("y") - int(pari.lift(z)), P)) > 0)
                rts.append(int(pari.lift(pari.Mod(pari.subst(self.th, "y", c), p))))
            sd = s * (2 * r - 1)

            def nonsq(v):
                return int(pow(v % p, (p - 1) // 2, p) != 1)
            imp = []
            for i in range(2):
                bits = []
                for j in range(3):
                    if j == i:
                        o = [rts[i] - rts[k] for k in range(3) if k != i]
                        bits += [0, nonsq(o[0] * o[1])]
                    else:
                        bits += [1, nonsq((rts[i] - rts[j]) * sd)]
                imp.append(tomask(bits))
        else:
            imp = []
        # kernel of [[N, 0, 0], [C2, B2, 0], [Cp, 0, Bp]] over F_2
        n = len(gens)
        nloc = len(cols[0]) - 11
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
        dim = ncols - F2rank(rows, ncols)
        if detail:
            return dim, dict(gens=gens, cols=cols, im2=im2, imp=imp, three=three, s=s, r=r, nloc=nloc)
        return dim


if __name__ == "__main__":
    d, p = int(sys.argv[1]), int(sys.argv[2])
    F = Field(d)
    print(F.selmer(p, detail=True))
