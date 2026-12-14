"""Shared arithmetic: primes, residue symbols, and products of many complex factors."""

import math

import numpy as np


def isprime(n):
    return n > 1 and all(n % d for d in range(2, math.isqrt(n) + 1))


def legendre(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def jacobi(a, n):
    a, t = a % n, 1
    while a:
        while a % 2 == 0:
            a //= 2
            t = -t if n % 8 in (3, 5) else t
        a, n = n, a
        t = -t if a % 4 == 3 and n % 4 == 3 else t
        a %= n
    return t if n == 1 else 0


def sym_int(v, p):
    """the integer in (−p/2, p/2] congruent to v mod p"""
    v %= p
    return v - p if v > p // 2 else v


def prod(v):
    """a product of many complex factors, kept in range by summing logarithms"""
    v = np.asarray(v)
    return complex(np.prod(v / np.abs(v)) * math.exp(np.sum(np.log(np.abs(v)))))


def squarefree(n):
    return all(n % (q * q) for q in range(2, math.isqrt(n) + 1))

