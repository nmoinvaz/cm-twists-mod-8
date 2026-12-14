"""2-Selmer group of E_γ over K = Q(√−d) by local conditions, as the kernel of a matrix over F_2.

E_γ: y² = x³ − 27c₄γ²x − 54c₆γ³, γ = ±√−d·λ with λ = A + Bω a generator of 𝔭 and the sign that gives good
reduction at 2. L = K(θ), θ a root of f = x³ − 27c₄x − 54c₆, has class number 1, units ±1, ε₁, ε₂, and one prime
𝔔 = (λ₂) over 2, with e = 3. E_γ has good reduction outside 𝔭, so Sel₂ lies in the S-units of L mod squares for
S = {𝔔} and the primes over 𝔭, with norm a square in K, and its conditions are at 𝔔 and over 𝔭.

Each generator x of those S-units gives a column of bits:
  - 3 for its norm N(x) = ±2^a λ^b in K^×/K^×²: the sign, a mod 2 and b mod 2;
  - 8 for its class in L_𝔔^×/L_𝔔^×²;
  - 2 at each prime 𝔓 over 𝔭, for its class in L_𝔓^×/L_𝔓^×²: v_𝔓(x) mod 2, and whether its unit part is a non-square.
Sel₂ is the set of products of generators whose norm bits vanish and whose bits at 𝔔 and over 𝔭 lie in the image of
E_γ there.

usage: uv run --with numpy --with cypari2 python src/selmer.py d p
"""
import sys

import cypari2

from lvalue import CURVES

pari = cypari2.Pari()
pari.allocatemem(2 * 10 ** 9, silent=True)

NORM, AT2 = 3, 8                                                         # bits of a column before those over 𝔭


def F2rank(vectors):
    """rank over F_2 of int bitmasks"""
    pivots = {}                                                          # leading bit: a vector with that leading bit
    for v in vectors:
        while v:
            top = v.bit_length() - 1
            if top not in pivots:
                pivots[top] = v
                break
            v ^= pivots[top]
    return len(pivots)


def tomask(bits):
    return sum(int(b) % 2 << i for i, b in enumerate(bits))


def kernel_dim(cols, im2, imp):
    """dim Sel₂: the dimension of the space of products of the generators, of columns cols, whose norm bits vanish and
    whose other bits lie in the span of im2 at 𝔔 and of imp over 𝔭. It is the number of unknowns, the generators and
    the two bases, less the rank of their columns."""
    vectors = [tomask(c) for c in cols]
    vectors += [b << NORM for b in im2]
    vectors += [b << (NORM + AT2) for b in imp]
    return len(vectors) - F2rank(vectors)


class Field:
    """K, L = K(θ) and the data at 2 for one d. Elements of K are polynomials in t = ω, of L polynomials in y."""

    def __init__(self, d):
        self.d = d
        _, self.c4, self.c6 = CURVES[d]
        self.norm_omega = (d + 1) // 4                                   # ω² − ω + N(ω) = 0
        self.Kpol = pari(f"t^2 - t + {self.norm_omega}")
        self.K = pari.bnfinit(self.Kpol, 1)
        self.f = pari(f"x^3 - 27*{self.c4}*x - 54*{self.c6}")
        self.Lpol = pari.subst(pari.polredabs(pari.rnfequation(pari.nfinit(self.Kpol), self.f)), "x", pari("y"))
        self.L = pari.bnfinit(self.Lpol, 1)
        assert int(self.L.bnf_get_no()) == 1
        self.omega = pari.lift(pari.nfroots(self.L, pari(f"x^2 - x + {self.norm_omega}"))[0])
        self.theta = pari.lift(pari.nfroots(self.L, self.f)[0])
        y = pari("y")
        self.sigma_y = next(a for a in pari.nfgaloisconj(self.L)        # σ(y), σ a generator of Gal(L/K)
                            if pari.Mod(pari.subst(self.omega, "y", a) - self.omega, self.Lpol) == 0 and a != y)
        self.units = [pari(-1)] + [pari.lift(pari.nfbasistoalg(self.L, u)) for u in self.L.bnf_get_fu()]
        self.Q = pari.idealprimedec(self.L, 2)[0]                        # 𝔔, with e = 3 and f = 2
        assert int(self.Q[2]) == 3 and int(self.Q[3]) == 2
        self.lam2 = self.generator(self.Q)
        # units ≡ 1 mod 𝔔⁷ are squares, 7 = 2e + 1, so the even factors of (O_L/𝔔⁷)^× give the units mod squares
        self.bid = pari.idealstar(self.L, pari.idealpow(self.L, self.Q, 7), 1)
        self.even = [i for i, c in enumerate(self.bid.bid_get_cyc()) if int(c) % 2 == 0]
        assert len(self.even) == 7
        # the same at 2 in K, where 2 is inert: units ≡ 1 mod 8 are squares
        self.Q2K = pari.idealprimedec(self.K, 2)[0]
        self.bidK = pari.idealstar(self.K, 8, 1)
        self.evenK = [i for i, c in enumerate(self.bidK.bid_get_cyc()) if int(c) % 2 == 0]
        assert len(self.evenK) == 3
        self.im2 = {}                                                    # image2, by the class of γ at 2
        self.good2 = {}                                                  # good_at_2, by the same class

    def KtoL(self, a):
        return pari.lift(pari.Mod(pari.subst(pari.lift(a), "t", self.omega), self.Lpol))

    def mulL(self, a, b):
        return pari.lift(pari.Mod(a * b, self.Lpol))

    def sigma(self, a, k=1):
        """σ^k(a)"""
        for _ in range(k):
            a = pari.lift(pari.Mod(pari.subst(a, "y", self.sigma_y), self.Lpol))
        return a

    def norm(self, x):
        """N_{L/K}(x) = x·σx·σ²x, as an element of L"""
        return self.mulL(self.mulL(x, self.sigma(x)), self.sigma(x, 2))

    def generator(self, P):
        """a generator of the prime P of L"""
        return pari.lift(pari.nfbasistoalg(self.L, pari.bnfisprincipal(self.L, P, 1)[1]))

    def primes_over(self, lamL, p):
        """the primes of L over 𝔭 = (λ): three of degree 1 if f has three roots mod p, else one of degree 3"""
        return [P for P in pari.idealprimedec(self.L, p) if int(pari.nfeltval(self.L, lamL, P)) > 0]

    def legendre(self, x, modpr, p):
        """(x/𝔓) at a prime 𝔓 of degree 1, for x prime to 𝔓; modpr = nfmodprinit(L, 𝔓)"""
        return 1 if pari.nfmodpr(self.L, x, modpr) ** ((p - 1) // 2) == 1 else -1

    def gamma(self, s, lam):
        """γ = s√−d·λ, with √−d = 2ω − 1"""
        return pari.lift(pari.Mod(s * (2 * pari("t") - 1) * lam, self.Kpol))

    def curve(self, gam):
        """E_γ over K"""
        return pari.ellinit([0, 0, 0, -27 * self.c4 * gam ** 2, -54 * self.c6 * gam ** 3], self.K)

    def good_at_2(self, gam):
        """whether E_γ has good reduction at 2, which depends only on the class of γ in K_2^×/K_2^×²"""
        key = tuple(self.k2(gam))
        if key not in self.good2:
            self.good2[key] = int(pari.elllocalred(self.curve(gam), self.Q2K)[0]) == 0
        return self.good2[key]

    def c2(self, a):
        """the class of a in L_𝔔^×/L_𝔔^×² as 8 bits: v_𝔔(a) mod 2, then the unit part a/λ₂^v mod 𝔔⁷"""
        v = int(pari.nfeltval(self.L, a, self.Q))
        u = pari.lift(pari.Mod(a * pari.Mod(self.lam2, self.Lpol) ** (-v), self.Lpol))
        lg = pari.ideallog(self.L, u, self.bid)
        return [v % 2] + [int(lg[i]) % 2 for i in self.even]

    def unit_class(self, a):
        """the class at 𝔔 of a 𝔔-unit a, as 7 bits: the key of ν_d in results/nu.json"""
        return tuple(self.c2(a)[1:])

    def k2(self, b):
        """the class of b ∈ K^× in K_2^×/K_2^×² as 4 bits"""
        v = int(pari.nfeltval(self.K, b, self.Q2K))
        u = pari.lift(pari.Mod(b, self.Kpol) / 2 ** v)
        lg = pari.ideallog(self.K, u, self.bidK)
        return [v % 2] + [int(lg[i]) % 2 for i in self.evenK]

    def norm_bits(self, x, lamL=1, P=None):
        """N(x) = ±2^a λ^b in K^×/K^×² as [sign, a mod 2, b mod 2], b read at the prime P over 𝔭; b = 0 without P"""
        nm = self.norm(x)
        a = int(pari.nfeltval(self.L, nm, self.Q)) // 3                  # v_𝔔 is 3 v₂ on K
        b = 0 if P is None else int(pari.nfeltval(self.L, nm, P))
        u = pari.lift(pari.Mod(nm, self.Lpol) / (pari.Mod(2, self.Lpol) ** a * pari.Mod(lamL, self.Lpol) ** b))
        assert u in (1, -1)
        return [int(u == -1), a % 2, b % 2]

    def bits_at(self, x, lamL, P, p):
        """the class of x in L_𝔓^×/L_𝔓^×² at a prime 𝔓 over 𝔭, as [v_𝔓(x) mod 2, whether the unit part is a
        non-square]. λ is a uniformizer at 𝔓. At degree 3 a unit is a square exactly where its norm to K_𝔭 is."""
        v = int(pari.nfeltval(self.L, x, P))
        unit = pari.lift(pari.Mod(x, self.Lpol) * pari.Mod(lamL, self.Lpol) ** (-v))
        if int(P[3]) == 3:
            unit = self.norm(unit)
        e = pari.nfmodpr(self.L, unit, pari.nfmodprinit(self.L, P))
        return [v % 2, int(e ** ((p - 1) // 2) != 1)]

    def image2(self, gam):
        """the image of E_γ(K_2) in L_𝔔^×/L_𝔔^×², of dimension 2, spanned by x(P) − γθ at points P with
        x(P) = (a + bω)/4^k; it depends only on the class of γ in K_2^×/K_2^×²"""
        key = tuple(self.k2(gam))
        if key in self.im2:
            return self.im2[key]
        a4 = pari.lift(pari.Mod(-27 * self.c4 * gam ** 2, self.Kpol))
        a6 = pari.lift(pari.Mod(-54 * self.c6 * gam ** 3, self.Kpol))
        gL = self.KtoL(gam)
        span = []
        t = pari("t")
        for k in range(4):
            for a in range(-12, 13):
                for b in range(-12, 13):
                    x = (a + b * t) / pari(4) ** k
                    fx = pari.lift(pari.Mod(x ** 3 + a4 * x + a6, self.Kpol))
                    if fx == 0 or not all(c == 0 for c in self.k2(fx)):  # x(P) for a point P over K_2
                        continue
                    m = tomask(self.c2(self.KtoL(x) - self.mulL(gL, self.theta)))
                    if F2rank(span + [m]) > len(span):
                        span.append(m)
                    if len(span) == 2:
                        self.im2[key] = span
                        return span
        raise RuntimeError(f"image at 2 has dimension {len(span)}")

    def image_p(self, Ps, r, s, p):
        """the image of E_γ(K_𝔭)/2 = E_γ[2] over the three primes 𝔓_j over 𝔭, when f has three roots ρ_j ≡ θ mod 𝔓_j.
        It is spanned by T_i = (γρ_i, 0), i = 1, 2. At 𝔓_j, j ≠ i, x − γθ at T_i is γ(ρ_i − ρ_j), of valuation 1 and
        unit part s√−d(ρ_i − ρ_j); at 𝔓_i it is the product of the other two, γ²(ρ_i − ρ_k)(ρ_i − ρ_l)."""
        rho = []
        for P in Ps:                                                     # θ mod 𝔓, through y mod 𝔓
            c = next(int(pari.lift(z)) for z in pari.polrootsmod(self.Lpol, p)
                     if int(pari.nfeltval(self.L, pari("y") - int(pari.lift(z)), P)) > 0)
            rho.append(int(pari.lift(pari.Mod(pari.subst(self.theta, "y", c), p))))
        gamma_unit = s * (2 * r - 1)                                     # γ/λ = s√−d ≡ s(2r − 1) mod 𝔭

        def nonsq(v):
            return int(pow(v % p, (p - 1) // 2, p) != 1)
        imp = []
        for i in range(2):
            bits = []
            for j in range(3):
                if j == i:
                    o1, o2 = (rho[i] - rho[k] for k in range(3) if k != i)
                    bits += [0, nonsq(o1 * o2)]
                else:
                    bits += [1, nonsq((rho[i] - rho[j]) * gamma_unit)]
            imp.append(tomask(bits))
        return imp

    def twist(self, p):
        """λ, γ, r and s at the prime p: λ = A + Bω generates a prime 𝔭 over p, ω ≡ r mod 𝔭, and γ = s√−d·λ with the
        sign s that gives E_γ good reduction at 2"""
        A, B = (int(x) for x in pari(f"qfbsolve(Qfb(1, 1, {self.norm_omega}), {p})"))
        lam = pari(f"{A} + {B}*t")
        r = -A * pow(B, -1, p) % p                                       # A + Br ≡ 0 mod 𝔭
        assert (r * r - r + self.norm_omega) % p == 0
        for s in (1, -1):
            gam = self.gamma(s, lam)
            if self.good_at_2(gam):
                return lam, gam, r, s
        raise ValueError("no twist with good reduction at 2")

    def selmer(self, p):
        """dim Sel₂(E_γ/K) at the prime p"""
        lam, gam, r, s = self.twist(p)
        lamL = self.KtoL(lam)
        Ps = self.primes_over(lamL, p)
        three = len(Ps) == 3
        if three:                                                        # 𝔓 = (ϖ) and its conjugates
            w = self.generator(Ps[0])
            gens = self.units + [self.lam2, w, self.sigma(w), self.sigma(w, 2)]
        else:
            assert len(Ps) == 1
            gens = self.units + [self.lam2, lamL]
        cols = []
        for x in gens:
            col = self.norm_bits(x, lamL, Ps[0]) + self.c2(x)
            for P in Ps:
                col += self.bits_at(x, lamL, P, p)
            cols.append(col)
        imp = self.image_p(Ps, r, s, p) if three else []                 # E_γ(K_𝔭)/2 = 0 when f has no root
        return kernel_dim(cols, self.image2(gam), imp)


if __name__ == "__main__":
    d, p = int(sys.argv[1]), int(sys.argv[2])
    print(f"d = {d}, p = {p}: dim Sel₂(E_γ/K) = {Field(d).selmer(p)}")
