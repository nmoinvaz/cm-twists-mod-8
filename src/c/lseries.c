/* L(φ, 1) by the sum of lvalue.lval, in C: φ((β)) = (β/𝔭) β, 𝔭 = (p, ω − r), ω = (1 + √−d)/2, and U(p).

   With N = dp and S(x) = Σ a_n/n e^(−2πnx/√N), L(φ, 1) = S(x) + w·conj(S(1/x)) at every cut x > 0, w the root
   number, as in lvalue.lval. The sum runs over β = a + bω, one of each ±β, with N(β) ≤ 12√N + 10, at the cuts 0.8, 1
   and 1.25 = 1/0.8. The cuts 1 and 1.25 give w, and the cut 0.8 a second value, whose distance from the first bounds
   the error. p < 2⁶³.

   usage: lseries d p r   prints "U |L| error seconds" */

#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef unsigned __int128 u128;

/* the Jacobi symbol (a/n), n odd */
static int jacobi(uint64_t a, uint64_t n)
{
    int s = 1;
    a %= n;
    while (a) {
        while (!(a & 1)) {
            a >>= 1;
            if ((n & 7) == 3 || (n & 7) == 5) s = -s;
        }
        uint64_t t = a;
        a = n, n = t;
        if ((a & 3) == 3 && (n & 3) == 3) s = -s;
        a %= n;
    }
    return n == 1 ? s : 0;
}

/* a mod p, for a of either sign */
static uint64_t mod_p(int64_t a, uint64_t p)
{
    return a >= 0 ? (uint64_t)a % p : (p - (uint64_t)(-a) % p) % p;
}

/* |η(ω)|² */
static double eta2(int d)
{
    double complex z = (1 + I * sqrt(d)) / 2, q = cexp(2 * I * M_PI * z), e = cexp(2 * I * M_PI * z / 24);
    double complex qn = 1;
    for (int n = 1; n < 40; n++) {
        qn *= q;
        e *= 1 - qn;
    }
    return cabs(e) * cabs(e);
}

int main(int argc, char **argv)
{
    if (argc != 4) { fprintf(stderr, "usage: lseries d p r\n"); return 2; }
    int d = atoi(argv[1]);
    uint64_t p = strtoull(argv[2], NULL, 10), r = strtoull(argv[3], NULL, 10);
    int64_t c = (d + 1) / 4;
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    double sqrt_N = sqrt((double)d * (double)p), sqrt_d = sqrt(d);
    int64_t nmax = (int64_t)(12 * sqrt_N) + 10;                         /* past nmax, e^(−2πn·0.8/√N) < e^(−60) */
    const double cut[3] = {0.8, 1.0, 1.25};
    double k[3];
    for (int j = 0; j < 3; j++) k[j] = -2 * M_PI * cut[j] / sqrt_N;
    double complex S[3] = {0, 0, 0};                                    /* S(cut[j]) */
    for (int64_t b = 0;; b++) {
        double disc = 4.0 * nmax - (double)d * b * b;                   /* N(a + bω) = a² + ab + cb² ≤ nmax */
        if (disc < 0) break;
        int64_t lo = (int64_t)floor((-b - sqrt(disc)) / 2), hi = (int64_t)ceil((-b + sqrt(disc)) / 2);
        uint64_t br = (uint64_t)((u128)b * r % p);
        for (int64_t a = lo; a <= hi; a++) {
            if (b == 0 && a <= 0) continue;                             /* one β per ±β */
            int64_t n = a * a + a * b + c * b * b;
            if (n <= 0 || n > nmax) continue;
            int chi = jacobi((br + mod_p(a, p)) % p, p);                /* (β/𝔭), as β ≡ a + br mod 𝔭 */
            if (!chi) continue;
            double complex term = chi * ((a + b / 2.0) + I * (b * sqrt_d / 2)) / (double)n;    /* φ((β))/N(β) */
            for (int j = 0; j < 3; j++) S[j] += term * exp(k[j] * (double)n);
        }
    }
    double complex S08 = S[0], S1 = S[1], S125 = S[2];
    double complex w = (S1 - S125) / (conj(S08) - conj(S1));            /* the cuts 1 and 1.25 */
    double complex L = S1 + w * conj(S1);
    double err = cabs(S08 + w * conj(S125) - L);                        /* the cut 0.8 */
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double U = pow((double)p, 0.25) * cabs(L) / (M_PI * eta2(d));
    printf("%.0f %.12g %.3g %.6f\n", round(U), cabs(L), err, (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec));
    return 0;
}
