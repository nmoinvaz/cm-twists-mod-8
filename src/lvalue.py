"""U(p) by the L-series: the central value L(φ, 1) of φ((β)) = (β/𝔭) β, a Hecke character of K = Q(√−d).

d is 11, 19, 43, 67 or 163, K = Q(√−d), ω = (1 + √−d)/2, and E is Gross's curve of conductor d² with CM by O_K,
below. For a prime p ≡ 3 mod 4 split in K and 𝔭 = (p, ω − r) over it,

    U(p) = p^¼ |L(φ, 1)| / (π |η(ω)|²)

is an even integer by Theorem B of PROOF.md, the same at 𝔭 and 𝔭̄. Adapted from heegner.py of theta-laws, where U(p)
is law (53).
"""

import cmath
import math

import numpy as np

CURVES = {                                                               # d: [a1, a2, a3, a4, a6], c4, c6
    11: ([0, -1, 1, -7, 10], 352, -6776),
    19: ([0, 0, 1, -38, 90], 1824, -77976),
    43: ([0, 0, 1, -860, 9707], 41280, -8387064),
    67: ([0, 0, 1, -7370, 243528], 353760, -210408408),
    163: ([0, 0, 1, -2174420, 1234136692], 104372160, -1066294102104),
}


def isprime(n):
    return n > 1 and all(n % d for d in range(2, math.isqrt(n) + 1))


def legendre(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def v2(n):
    """the exponent of 2 in n ≠ 0"""
    return (n & -n).bit_length() - 1


def primes(d, top):
    """the primes 11 ≤ p < top with p ≡ 3 mod 4 split in K"""
    return [p for p in range(11, top, 4) if p != d and isprime(p) and legendre(-d, p) == 1]


def eta2(d):
    """|η(ω)|²"""
    z = (1 + 1j * math.sqrt(d)) / 2
    q = cmath.exp(2j * math.pi * z)
    e = cmath.exp(2j * math.pi * z / 24)
    for n in range(1, 40):
        e *= 1 - q ** n
    return abs(e) ** 2


def lval(d, p, r):
    """L(φ, 1) for 𝔭 = (p, ω − r), and a bound on its error.

    Over Q, L(φ, s) has weight 2 and conductor N = dp. With S(x) = Σ a_n/n e^(−2πnx/√N), the approximate functional
    equation gives L(φ, 1) = S(x) + w·conj(S(1/x)) at every cut x > 0, w the root number. The cuts 1 and 1.25 give w,
    and the cut 0.8 a second value, whose distance from the first bounds the error.
    """
    c, sqrt_d, sqrt_N = (d + 1) // 4, math.sqrt(d), math.sqrt(d * p)
    nmax = int(12 * sqrt_N) + 10                                         # past nmax, e^(−2πn·0.8/√N) < e^(−60)
    a_n = np.zeros(nmax + 1, dtype=complex)
    for b in range(int(math.sqrt(4 * nmax / d)) + 2):
        disc = 4 * nmax - d * b * b                                      # β = a + bω has N(β) = a² + ab + cb²
        if disc < 0:
            break
        a = np.arange(math.floor((-b - math.sqrt(disc)) / 2), math.ceil((-b + math.sqrt(disc)) / 2) + 1)
        if b == 0:
            a = a[a > 0]                                                 # one β per ideal (β), as O_K^× = ±1
        n = a * a + a * b + c * b * b
        keep = (n > 0) & (n <= nmax)
        a, n = a[keep], n[keep]
        chi = np.array([legendre(int(t), p) for t in (a + b * r) % p])  # (β/𝔭), as β ≡ a + br mod 𝔭
        np.add.at(a_n, n, chi * (a + b / 2 + 1j * b * sqrt_d / 2))
    n = np.arange(1, nmax + 1)
    a_n = a_n[1:]

    def at(x):
        """S(x) and conj(S(1/x))"""
        return (np.sum(a_n / n * np.exp(-2 * np.pi * n * x / sqrt_N)),
                np.sum(np.conj(a_n) / n * np.exp(-2 * np.pi * n / (x * sqrt_N))))
    a1, b1 = at(1.0)
    a2, b2 = at(1.25)
    w = (a1 - a2) / (b2 - b1)
    a3, b3 = at(0.8)
    return a1 + w * b1, abs(a3 + w * b3 - a1 - w * b1)


def uval(d, p, r):
    """U(p) at 𝔭 = (p, ω − r), rounded to an integer"""
    return round(p ** 0.25 * abs(lval(d, p, r)[0]) / (math.pi * eta2(d)))
