"""Sel₂(E_γ/K) as a function Φ of 2-adic data and the spin, by Hilbert reciprocity: Lemma 3 of PROOF.md.

Three roots: generators −1, ε₁, ε₂, λ₂, ϖ, σϖ, σ²ϖ of the S-units of L mod squares, λ = N(ϖ), γ = ±√−d·λ with good
reduction at 2. Every Legendre symbol at a prime over 𝔭 of a generator or of a conjugate of β₀ = s₀√−d(θ − σθ) is a
2-adic Hilbert symbol (·, ϖ)_𝔔, except the spin s = (σϖ/𝔓) itself; (σ²ϖ/𝔓) = s·(ϖ, σϖ)_𝔔. So dim Sel₂ = Φ(c, s)
with c the class of ϖ in L_𝔔^×/L_𝔔^×².

No root: generators −1, ε₁, ε₂, λ₂, λ; the symbols at 𝔭 are those of norms, (−1/p) = −1 and (2/p), so dim Sel₂ is a
function of the class of λ mod 8.

usage: uv run --with numpy --with cypari2 python src/phi.py d
"""
import sys

import selmer
from selmer import kernel_dim, pari, tomask


def hilbert(F, a, b):
    """the Hilbert symbol (a, b)_𝔔"""
    return int(pari.nfhilbert(F.L, a, b, F.Q))


def bit(sign):
    """0 for +1, 1 for −1"""
    return 0 if sign == 1 else 1


class Phi:
    def __init__(self, d):
        self.F = F = selmer.Field(d)
        self.sqrt_d = F.KtoL(2 * pari("t") - 1)                         # √−d = 2ω − 1
        dtheta = F.theta - F.sigma(F.theta)
        self.s0 = next(s for s in (1, -1) if self.square_at_3_and_d(F.mulL(s * self.sqrt_d, dtheta)))
        self.beta0 = F.mulL(self.s0 * self.sqrt_d, dtheta)
        self.fixed = F.units + [F.lam2]                                  # the generators that do not depend on p
        self.fixed_norm = [F.norm_bits(x) for x in self.fixed]
        self.fixed_c2 = [F.c2(x) for x in self.fixed]

    def square_at_3_and_d(self, b):
        """whether b is a square at every prime of L over 3 and over d"""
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
                u = pari.lift(pari.Mod(b, F.Lpol) * pari.Mod(unif, F.Lpol) ** (-v))
                r = pari.nfmodpr(F.L, u, pari.nfmodprinit(F.L, P))
                if r ** ((int(P[0]) ** int(P[3]) - 1) // 2) != 1:
                    return False
        return True

    def good_twist(self, lam):
        """s and γ = s√−d·λ with E_γ good at 2, checking that exactly one sign is"""
        F = self.F
        out = [(s, F.gamma(s, lam)) for s in (1, -1)]
        out = [(s, gam) for s, gam in out if F.good_at_2(gam)]
        assert len(out) == 1, "not exactly one sign with good reduction at 2"
        return out[0]

    def three(self, x, s):
        """Φ(c, s): dim Sel₂ for ϖ in the class c of x and the spin s. ϖ_j = σ^j ϖ generates 𝔓_j = σ^j 𝔓."""
        F = self.F
        ws = [x, F.sigma(x), F.sigma(x, 2)]
        lam = self.toK(F.norm(x))
        s_gam, gam = self.good_twist(lam)
        s2 = s * hilbert(F, ws[0], ws[1])                                # (σ²ϖ/𝔓) = s·(ϖ, σϖ)_𝔔

        def sym(i, j):
            """(ϖ_i/𝔓_j) = (σ^(i−j) ϖ/𝔓) for i ≠ j; for i = j, the symbol of the unit part ϖ_j/λ = 1/(ϖ_k ϖ_l)"""
            if i == j:
                return s * s2
            return s if (i - j) % 3 == 1 else s2
        cols = []
        for u, norm_bits, c2 in zip(self.fixed, self.fixed_norm, self.fixed_c2):
            col = norm_bits + c2
            for j in range(3):
                col += [0, bit(hilbert(F, u, ws[j]))]                    # (u/𝔓_j) = (u, ϖ_j)_𝔔
            cols.append(col)
        for i in range(3):
            col = [0, 0, 1] + F.c2(ws[i])                                # N(ϖ_i) = λ
            for j in range(3):
                col += [int(i == j), bit(sym(i, j))]
            cols.append(col)

        def leg_beta(i, j):
            """(s_γ√−d(ρ_i − ρ_j)/𝔓_j) = (β_ij/𝔓₁), β_ij = s_γ√−d(σ^(1−i)θ − σ^(1−j)θ), counting from 1:
            𝔓_i = σ^(i−1)𝔓 and ρ_i ≡ θ mod 𝔓_i"""
            a = (1 - i) % 3
            e = (i - j) % 3
            if e == 1:                                                   # σ^a(θ − σθ)
                sign, conj = 1, a
            else:                                                        # σ^a(θ − σ²θ) = −σ^(a+2)(θ − σθ)
                sign, conj = -1, (a + 2) % 3
            tot = s_gam * self.s0 * sign                                 # β_ij = tot · σ^conj(β₀)
            leg_sign = 1 if tot == 1 else -1                             # (−1/p) = −1
            return leg_sign * hilbert(F, F.sigma(self.beta0, conj), ws[0])
        imp = []                                                         # the images of T₁ and T₂, as in selmer.py
        for i in range(2):
            bits = []
            for j in range(3):
                if j == i:
                    o = [leg_beta(i + 1, k + 1) for k in range(3) if k != i]
                    bits += [0, bit(o[0] * o[1])]
                else:
                    bits += [1, bit(leg_beta(i + 1, j + 1))]
            imp.append(tomask(bits))
        return kernel_dim(cols, F.image2(gam), imp)

    def none(self, lam):
        """dim Sel₂ when f has no root mod p, for λ in K"""
        F = self.F
        _, gam = self.good_twist(lam)
        p8 = int(pari.lift(pari.norm(pari.Mod(lam, F.Kpol)))) % 8
        cols = []
        for norm_bits, c2 in zip(self.fixed_norm, self.fixed_c2):        # (u/𝔓) = (N(u)/p), N(u) = ±2^a
            sym = 1
            if norm_bits[0]:
                sym *= -1                                                # (−1/p) = −1
            if norm_bits[1]:
                sym *= 1 if p8 in (1, 7) else -1                         # (2/p)
            cols.append(norm_bits + c2 + [0, bit(sym)])
        cols.append([0, 0, 1] + F.c2(F.KtoL(lam)) + [1, 0])              # λ: N(λ) = λ³, v_𝔓(λ) = 1
        return kernel_dim(cols, F.image2(gam), [])

    def toK(self, a):
        """an element of L lying in K, as c₀ + c₁·t"""
        F = self.F
        M = pari.matconcat([pari.nfalgtobasis(F.L, 1), pari.nfalgtobasis(F.L, F.omega)])
        sol = pari.matinverseimage(M, pari.nfalgtobasis(F.L, a))
        assert len(sol) == 2
        return sol[0] + sol[1] * pari("t")


if __name__ == "__main__":
    d = int(sys.argv[1])
    print(f"d = {d}: s₀ = {Phi(d).s0:+d}")
