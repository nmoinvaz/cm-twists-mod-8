"""Law 53: Hopkins's L-values over the six fields Q(√−d) of class number 1 with d ≡ 3 mod 4 prime, mod p.

Let d be 7, 11, 19, 43, 67 or 163, K = Q(√−d), and E the curve over Q of conductor d² with CM by O_K, below. Let
p ≡ 3 mod 4 be a prime split in K, 𝔭 a prime over p, and φ((β)) = (β/𝔭) β, of conductor 𝔭, as in (52). With
z_d = (1 + √−d)/2,

    U(p) = p^¼ |L(φ, 1)| / (π |η(z_d)|²)

is an integer: odd at d = 7, where it is H(p) of (52), and even at d ≡ 3 mod 8. Let k = (p + 1)/2, e_k = Σ' λ^(−k)
over the period lattice of E, as e_j in (52), and E_k(c₄, c₆) the weight k Eisenstein series written in E₄ and E₆,
at E₄ = c₄ and E₆ = c₆, as in (50). Then

    (53) U(p)² ≡ (−d)^(−k/2) e_k² ≡ (−d)^(−k/2) h(−p)² E_k(c₄, c₆)²   (mod p)

No sign enters, and |U| < p/2 gives U(p). U(p) = 0, so L(φ, 1) = 0, exactly where p | e_k. The second form is the
first by e_k = (−1)^(k/2+1) (B_k/k!) E_k(c₄, c₆), h(−p) ≡ −2 B_k and Mordell's ((p−1)/2)! ≡ ±1.

|L(φ, 1)|² is L(1) of the twist E_γ of E over K by γ = ±√−d·π_𝔭, π_𝔭 a generator of 𝔭, with the sign that makes
the conductor odd; it is then 𝔭². By BSD, U(p)² = 4 t_𝔭 Ш/|E_γ(K)_tors|², with t_𝔭 ∈ {1, 4} the Tamagawa number
at 𝔭.

The script computes L(φ, 1) from the approximate functional equation, with numpy, and e_k mod p from the Laurent
series of ℘, at every such prime below --max. It checks the second form exactly below 400, and with --sha the BSD
line by PARI below that bound. It also counts the sign of U against s₊^(−k/2) e_k, with s₊ the square root of −d mod
p that is a square: (52) gives it at d = 7, and no rule is known at the other five.

Controls, where U ≠ 0: e_(k−2) or e_(k+2) for e_k, and (−d)^(1−k/2) for (−d)^(−k/2).

usage: uv run --with numpy [--with cypari2] python laws/heegner.py [--max 20000] [--jobs 4] [--sha 0]
"""

import argparse
import cmath
import math
import multiprocessing
from collections import Counter

import numpy as np

from common import isprime, legendre

CURVES = {                                                               # d: [a1, a2, a3, a4, a6], c4, c6
    7: ([1, -1, 0, -2, -1], 105, 1323),
    11: ([0, -1, 1, -7, 10], 352, -6776),
    19: ([0, 0, 1, -38, 90], 1824, -77976),
    43: ([0, 0, 1, -860, 9707], 41280, -8387064),
    67: ([0, 0, 1, -7370, 243528], 353760, -210408408),
    163: ([0, 0, 1, -2174420, 1234136692], 104372160, -1066294102104),
}


def eta2(d):
    """|η(z_d)|², z_d = (1 + √−d)/2"""
    z = (1 + 1j * math.sqrt(d)) / 2
    q = cmath.exp(2j * math.pi * z)
    e = cmath.exp(2j * math.pi * z / 24)
    for n in range(1, 40):
        e *= 1 - q ** n
    return abs(e) ** 2


def lval(d, p, r):
    """L(φ, 1) for φ((β)) = (β/𝔭) β, 𝔭 = (p, ω − r), ω = (1 + √−d)/2, of conductor dp and weight 2"""
    c, sd, sq = (d + 1) // 4, math.sqrt(d), math.sqrt(d * p)
    M = int(12 * sq) + 10
    an = np.zeros(M + 1, dtype=complex)
    for b in range(int(math.sqrt(4 * M / d)) + 2):
        disc = 4 * M - d * b * b                                        # a² + ab + c b² ≤ M
        if disc < 0:
            break
        a = np.arange(math.floor((-b - math.sqrt(disc)) / 2), math.ceil((-b + math.sqrt(disc)) / 2) + 1)
        if b == 0:
            a = a[a > 0]                                                 # one β per ±β
        n = a * a + a * b + c * b * b
        keep = (n > 0) & (n <= M)
        a, n = a[keep], n[keep]
        chi = np.array([legendre(int(t), p) for t in (a + b * r) % p])
        np.add.at(an, n, chi * (a + b / 2 + 1j * b * sd / 2))
    n = np.arange(1, M + 1)
    an = an[1:]

    def half(x):
        return (np.sum(an / n * np.exp(-2 * np.pi * n * x / sq)),
                np.sum(np.conj(an) / n * np.exp(-2 * np.pi * n / (x * sq))))
    a1, b1 = half(1.0)
    a2, b2 = half(1.25)
    w = (a1 - a2) / (b2 - b1)                                           # the root number, from two cuts
    a3, b3 = half(0.8)
    return a1 + w * b1, abs(a3 + w * b3 - a1 - w * b1)                  # the value, and a third cut's distance


def eis(p, j, c4, c6):
    """e_j mod p, j = 2n + 2, from ℘ = z⁻² + Σ c_n z^(2n), c₁ = g₂/20, c₂ = g₃/28, e_(2n+2) = c_n/(2n + 1)"""
    n0 = j // 2 - 1
    inv = lambda x: pow(int(x) % p, -1, p)                              # noqa: E731
    c = np.zeros(max(n0, 2) + 1, dtype=np.int64)
    c[1] = c4 * inv(12 * 20) % p
    c[2] = c6 * inv(216 * 28) % p
    for k in range(3, n0 + 1):
        c[k] = 3 * int(np.dot(c[1:k - 1], c[k - 2:0:-1]) % p) * inv((2 * k + 3) * (k - 2)) % p
    return int(c[n0]) * inv(2 * n0 + 1) % p


def classno(D):
    """h(D) for D < 0, by reduced forms"""
    h, b = 0, D % 2
    while 3 * b * b <= -D:
        q = (b * b - D) // 4
        a = max(b, 1)
        while a * a <= q:
            if q % a == 0:
                cc = q // a
                h += 1 if b == 0 or a == b or a == cc else 2
            a += 1
        b += 2
    return h


def primes(d, top):
    return [p for p in range(11, top, 4) if p != d and isprime(p) and legendre(-d, p) == 1]


def tally(job):
    """the counters of main at one (d, p)"""
    d, p = job
    _, c4, c6 = CURVES[d]
    c = Counter()
    m = (p - 3) // 4
    e0, em, ep = eis(p, 2 * m + 2, c4, c6), eis(p, 2 * m, c4, c6), eis(p, 2 * m + 4, c4, c6)
    roots = [x for x in range(p) if (x * x - x + (d + 1) // 4) % p == 0]
    Us = []
    for r in roots:                                                      # 𝔭 and 𝔭̄
        L, chk = lval(d, p, r)
        Uf = p ** 0.25 * abs(L) / (math.pi * eta2(d))
        Us.append(round(Uf))
        c["err"] = max(c["err"], abs(Uf - round(Uf)), chk)
    U = Us[0]
    c["same"] += Us[0] == Us[1]
    g = pow(-d % p, -(m + 1), p)
    c["n"] += 1
    c["law"] += U * U % p == g * e0 * e0 % p
    if U:                                                                # where U = 0, every line holds
        c["e(2m)"] += U * U % p == g * em * em % p
        c["e(2m+4)"] += U * U % p == g * ep * ep % p
        c["(−d)^−m"] += U * U % p == pow(-d % p, -m, p) * e0 * e0 % p
    c["half"] += 2 * U < p
    c["zero"] += U == 0
    c["e zero"] += e0 == 0
    c["zero both"] += (U == 0) == (e0 == 0)
    c["odd"] += U % 2
    c["0 mod 4"] += U % 4 == 0
    c["U", U] += 1
    if U:
        s = next(x for x in (2 * r - 1 for r in roots) if legendre(x, p) == 1) % p      # s₊
        c["plus"] += U % p == pow(s, -(m + 1), p) * e0 % p
        c["signed"] += 1
    return c


def ekform(top):
    """e_k ≡ (−1)^((p−3)/4) h*(−p) E_k(c₄, c₆) mod p, exactly, at the primes below top"""
    from cmrank1 import eisenstein
    ok = n = 0
    for d, (_, c4, c6) in CURVES.items():
        for p in primes(d, top):
            m = (p - 3) // 4
            Ek = eisenstein(2 * m + 2, c4, c6)
            h = classno(-p)
            hs = h if h % 4 == 1 else -h
            n += 1
            ok += (eis(p, 2 * m + 2, c4, c6) - (-1) ** m * hs * Ek.numerator * pow(Ek.denominator, -1, p)) % p == 0
    return ok, n


def sha(d, top):
    """U(p)² against 4 t_𝔭 Ш/|E_γ(K)_tors|² for the twist with odd conductor, by PARI"""
    import cypari2
    pari = cypari2.Pari()
    pari.allocatemem(4 * 10**9, silent=True)
    pari(f"K = nfinit(t^2 + {d})")
    _, c4, c6 = CURVES[d]
    cc = (d + 1) // 4
    ok = n = 0
    for p in primes(d, top):
        r = next(x for x in range(p) if (x * x - x + cc) % p == 0)
        U = round(p ** 0.25 * abs(lval(d, p, r)[0]) / (math.pi * eta2(d)))
        R = 2 * math.isqrt(p) + 2
        A, B = next((a, b) for b in range(1, R) for a in range(-R - b, R)
                    if a * a + a * b + cc * b * b == p)                  # 𝔭 or 𝔭̄ = (A + Bω): U is the same at both
        for sg in (1, -1):
            try:
                pari(f"g = Mod({sg}*t*({A} + {B}*(1 + t)/2), t^2 + {d}); "
                     f"E = ellinit([0, 0, 0, -27*{c4}*g^2, -54*{c6}*g^3], K); gr = ellglobalred(E)")
                if int(pari("idealnorm(K, gr[1])")) % 2 == 0:
                    continue
                S = float(pari("lfun(lfuncreate(E), 1) / ellbsd(E)"))
                rhs = 4 * int(pari("gr[3]")) * S / int(pari("elltors(E)[1]")) ** 2
            except cypari2.PariError:
                continue
            n += 1
            ok += abs(rhs - U * U) < 1e-6
    return ok, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max", type=int, default=20000)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--sha", type=int, default=0)
    args = ap.parse_args()
    jobs = sorted(((d, p) for d in CURVES for p in primes(d, args.max)), key=lambda j: -j[1])
    with multiprocessing.Pool(args.jobs) as pool:
        parts = pool.map(tally, jobs, chunksize=1)
    print(f"# primes p ≡ 3 mod 4 split in Q(√−d) below {args.max:,}, at both primes over p; U(p) = p^¼ |L(φ, 1)| / "
          f"(π |η(z_d)|²), k = (p + 1)/2")
    tot = Counter()
    for d in CURVES:
        c = sum((x for x, j in zip(parts, jobs) if j[0] == d), Counter())
        tot += c
        n = c["n"]
        top = max(k[1] for k in c if isinstance(k, tuple) and k[0] == "U")
        par = f"odd at {c['odd']}" if d == 7 else f"even at {n - c['odd']}, ≡ 0 mod 4 at {c['0 mod 4']}"
        print(f"d = {d}, E = {CURVES[d][0]}: {n} p; U(p) within {c['err']:.1e} of an integer, the same at 𝔭 and 𝔭̄ at "
              f"{c['same']}, {par}, largest {top}")
        print(f"(53) d = {d}: U² ≡ (−d)^(−k/2) e_k² at {c['law']} of {n}; where U ≠ 0, e_(k−2) (control) at "
              f"{c['e(2m)']}, e_(k+2) (control) at {c['e(2m+4)']} and (−d)^(1−k/2) (control) at {c['(−d)^−m']} of "
              f"{c['signed']}; |U| < p/2 at {c['half']}; "
              f"U = 0 at {c['zero']}, p | e_k at {c['e zero']}, both or neither at {c['zero both']}; "
              f"U ≡ +s₊^(−k/2) e_k at {c['plus']} of {c['signed']}")
    print(f"(53) all six: U² ≡ (−d)^(−k/2) e_k² at {tot['law']} of {tot['n']}")
    ok, n = ekform(400)
    print(f"(53) e_k ≡ (−1)^((p−3)/4) h*(−p) E_k(c₄, c₆), h* = ±h(−p) ≡ 1 mod 4, exactly at {ok} of {n} (d, p) "
          f"below 400")
    if args.sha:
        for d in CURVES:
            ok, n = sha(d, args.sha)
            print(f"(53) d = {d}: U(p)² = 4 t_𝔭 Ш/|E_γ(K)_tors|² at {ok} of {n} p below {args.sha:,}, by PARI")


if __name__ == "__main__":
    main()
