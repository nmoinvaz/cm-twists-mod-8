# cm-twists-mod-8

Laws (64) and (65) of theta-laws tell when $`L(E_\gamma/K, 1)`$ has the least 2-adic valuation BSD allows. Here $`E`$ is Gross's CM curve over $`K = \mathbb Q(\sqrt{-d})`$, $`d \in \{11, 19, 43, 67, 163\}`$, and $`E_\gamma`$ is its twist by a prime $`p \equiv 3 \pmod 4`$ that splits in $`K`$.

This repo proves the Selmer half of both laws: [Theorem A](PROOF.md#theorem-a). A spin or a root count decides whether $`\mathrm{Sel}_2(E_\gamma/K) = 0`$. Where it is, $`E_\gamma(K)`$ has rank 0 and $`Ш[2] = 0`$, shown in milliseconds even at a 100-digit prime.

The L-value half, [Conjecture B](PROOF.md#conjecture-b), is still open. It holds at every prime below 300,000.

| | $`d = 11, 19, 67`$ | $`d = 43, 163`$ |
|---|---|---|
| $`f`$ with no root mod $`p`$ | $`\mathrm{Sel}_2 = 0`$ | $`\mathrm{Sel}_2 \cong (\mathbb Z/2)^2`$ |
| $`f`$ with three roots | $`\mathrm{Sel}_2 = 0`$ exactly where $`(\sigma\varpi/\mathfrak P) = \nu_d(\varpi)`$ | $`\mathrm{Sel}_2 = 0`$ exactly where $`g`$ has no root mod $`p`$ |
| primes with rank 0 proven | about 5/6 | about 1/4 |

## Speed

![Time to show rank 0 at one prime](docs/perf.svg)

Ours are the laws and the 2-descent by local conditions of [`selmer.py`](src/selmer.py). The existing methods are Denis Simon's 2-descent and the L-series sum. The laws come in Python and in C:

| at 100 digits | Python | C |
|---|---|---|
| ours: (65) at $`d = 11`$ | 7.8 ms | 7.6 ms |
| ours: (64) at $`d = 43`$ | 4.3 ms | 0.43 ms |
| ours: descent by local conditions | 22 ms | |
| existing: Simon's 2-descent | stopped at the 10-min cap | |
| existing: L-series sum at $`d = 11`$ | | $`\ge 10^{44}`$ s, extrapolated |

- **(65).** Almost all of its time goes to finding a generator of a prime of $`L`$ inside PARI, which both versions call. So C barely helps.
- **(64).** A root count of a quartic mod $`p`$. The Python version does the polynomial arithmetic itself, while C calls PARI's `FpX_nbroots`, so C is 10 times faster: 1 µs at 4 digits.
- **Simon's 2-descent**, the open-source tool for curves over number fields, as SageMath ships it. It runs as a GP script.
  - At $`d = 11`$ it needs about a second up to 16 digits. From 20 digits it reaches the cap, except once at 30 digits (3 min).
  - At $`d = 43`$ it finishes at no size: it reaches the cap, or once fills PARI's 2 GB stack.
- **The L-series sum** grows like $`\sqrt p`$. In C it is 20 to 37 times faster than in Python: 2.1 s against 75 s at 12 digits at $`d = 11`$, and 5 to 6 min at 16 digits. The dashed line carries it on as $`\sqrt p`$, a lower bound.

[`results/bench.json`](results/bench.json) has every number.

## The laws

Let $`f = x^3 - 27c_4x - 54c_6`$ be the 2-division cubic of $`E`$ and $`L = K(E[2])`$, cyclic cubic over $`K`$ with generator $`\sigma`$. $`U(p) = p^{1/4}|L(\varphi, 1)|/(\pi|\eta(z_d)|^2)`$ is the integer of theta-laws (53). Where $`f`$ has three roots mod $`p`$, $`4 \mid U(p)`$ by law (54) of theta-laws, and:

```math
\text{(65)}\quad d = 11, 19, 67:\qquad U(p) \equiv 4 \pmod 8 \iff \Bigl(\frac{\sigma\varpi}{\mathfrak P}\Bigr) = \nu_d(\varpi)
```

```math
\text{(64)}\quad d = 43, 163:\qquad U(p) \equiv 4 \pmod 8 \iff g \text{ has no root mod } p
```

- **The spin.** $`\varpi`$ generates a prime $`\mathfrak P`$ of $`L`$ over $`\mathfrak p`$, and $`(\sigma\varpi/\mathfrak P)`$ is its spin, as in [Friedlander, Iwaniec, Mazur and Rubin](https://arxiv.org/abs/1110.6331). $`\nu_d`$ is a sign read from $`\varpi \bmod 4`$, tabulated in [`results/nu.json`](results/nu.json).
- **The quartic.** $`g`$ is $`x^4 - 2x - 1`$ at 43 and $`x^4 - 2x^2 - 2x - 2`$ at 163.

Both laws are Theorem A with Conjecture B.

## Proof

[PROOF.md](PROOF.md) has the statements and the proof. In outline:
1. **The Selmer group as a kernel.** $`L`$ has class number 1 and one prime over 2. So $`\mathrm{Sel}_2(E_\gamma/K)`$ is the kernel of a matrix over $`\mathbb F_2`$, with conditions only at 2 and over $`\mathfrak p`$.
2. **Reciprocity.** Hilbert reciprocity turns every entry into a 2-adic Hilbert symbol of $`\varpi`$, except the spin. This uses a check that one element is a square at every prime over 3 and $`d`$.
3. **The finite check.** That leaves a function of the class of $`\varpi`$ at 2, which takes 64 values, and of the spin. [`check.py`](src/check.py) evaluates it at all of them.

## Evidence

| file | test | result |
|---|---|---|
| [`check.txt`](results/check.txt) | the finite check of Theorem A | holds in all five fields |
| [`spin.txt`](results/spin.txt) | (65) at the three-root primes below 300,000, $`\nu_d`$ from Theorem A, none fitted | 5,997 of 5,997 with $`U \ne 0`$; all 496 zeros where the spin $`\ne \nu_d`$ |
| [`quartic.txt`](results/quartic.txt) | (64) below 300,000, at $`p \equiv 3 \pmod 4`$ | 3,259 of 3,259 with no root; 1,092 of 1,092 with four |
| [`validate.txt`](results/validate.txt) | Lemma 3 and Conjecture B at every prime below 300,000 | Lemma 3 at 32,524 of 32,524; Conjecture B at 31,857 of 31,857 with $`U \ne 0`$ |

## Scripts

| script | does |
|---|---|
| [`selmer.py`](src/selmer.py) | $`\mathrm{Sel}_2(E_\gamma/K)`$ by local conditions |
| [`phi.py`](src/phi.py) | the same, from the class of $`\varpi`$ at 2 and the spin |
| [`check.py`](src/check.py) | the finite check of Theorem A, and $`\nu_d`$ |
| [`spin.py`](src/spin.py), [`quartic.py`](src/quartic.py) | (65) and (64) against $`U(p)`$ |
| [`validate.py`](src/validate.py) | Lemma 3 and Conjecture B at every prime |
| [`c/law.c`](src/c/law.c) | (65) and (64) in C, with PARI's library |
| [`c/lseries.c`](src/c/lseries.c) | the L-series sum of `heegner.py` in C |
| [`bench.py`](src/bench.py), [`graph.py`](src/graph.py) | the timings and the graph |

[`heegner.py`](src/heegner.py), [`heegner3.py`](src/heegner3.py), [`heegner5.py`](src/heegner5.py) and [`common.py`](src/common.py) come unchanged from theta-laws. They compute $`U(p)`$ by the L-series. [`data_graphs.py`](src/data_graphs.py) is vendored for the graph.

`./run.sh` regenerates everything. It needs `uv`, and PARI's C library for `src/c` (`brew install pari`); the Python scripts get PARI from `cypari2`.

## Sources

- **Spins.** Friedlander, Iwaniec, Mazur, Rubin, [The spin of prime ideals](https://arxiv.org/abs/1110.6331); Koymans, Milovic, [Spins of prime ideals and the negative Pell equation](https://arxiv.org/abs/1611.10337).
- **2-adic L-values of CM curves.** Coates, Kim, Liang, Zhao, [arXiv:1303.5218](https://arxiv.org/abs/1303.5218); Kezuka, [arXiv:1605.08245](https://arxiv.org/abs/1605.08245); Coates, Li, [arXiv:1904.05756](https://arxiv.org/abs/1904.05756); Kezuka, Li, [arXiv:2305.08689](https://arxiv.org/abs/2305.08689); Cai, Li, Zhai, [arXiv:1712.01271](https://arxiv.org/abs/1712.01271).
- **Simon's 2-descent.** `ell.gp` as [SageMath ships it](https://github.com/sagemath/sage/tree/develop/src/sage/ext_data/pari/simon); its rational sibling became PARI's [`ellrank`](https://pari.math.u-bordeaux.fr/archives/pari-dev-2102/msg00003.html).
