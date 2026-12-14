/* L(φ, 1) by the sum of heegner.lval, in C: φ((β)) = (β/𝔭) β, 𝔭 = (p, ω − r), ω = (1 + √−d)/2, and U(p).

   The sum runs over β = a + bω, one of each ±β, with N(β) ≤ 12√(dp) + 10, at the cuts 0.8, 1 and 1.25 of the
   approximate functional equation. Two cuts give the root number and the third the error, as in heegner.py.
   p < 2⁶³.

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

/* |η(z_d)|², z_d = (1 + √−d)/2 */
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

    double sq = sqrt((double)d * (double)p), sd = sqrt(d);
    int64_t M = (int64_t)(12 * sq) + 10;
    const double cut[3] = {0.8, 1.0, 1.25};
    double k[3];
    for (int j = 0; j < 3; j++) k[j] = -2 * M_PI * cut[j] / sq;
    double complex S[3] = {0, 0, 0};                                    /* Σ a_n/n e^(−2πn·cut/√(dp)) */
    for (int64_t b = 0;; b++) {
        double disc = 4.0 * M - (double)d * b * b;                      /* a² + ab + c b² ≤ M */
        if (disc < 0) break;
        int64_t lo = (int64_t)floor((-b - sqrt(disc)) / 2), hi = (int64_t)ceil((-b + sqrt(disc)) / 2);
        uint64_t br = (uint64_t)((u128)b * r % p);
        for (int64_t a = lo; a <= hi; a++) {
            if (b == 0 && a <= 0) continue;                             /* one β per ±β */
            int64_t n = a * a + a * b + c * b * b;
            if (n <= 0 || n > M) continue;
            uint64_t x = a >= 0 ? (br + (uint64_t)a % p) % p : (br + p - (uint64_t)(-a) % p) % p;
            int chi = jacobi(x, p);
            if (!chi) continue;
            double complex beta = chi * ((a + b / 2.0) + I * (b * sd / 2)) / (double)n;
            for (int j = 0; j < 3; j++) S[j] += beta * exp(k[j] * (double)n);
        }
    }
    /* half(x) of heegner.py is (S(x), conj S(1/x)) */
    double complex a1 = S[1], b1 = conj(S[1]), a2 = S[2], b2 = conj(S[0]), a3 = S[0], b3 = conj(S[2]);
    double complex w = (a1 - a2) / (b2 - b1);                           /* the root number, from two cuts */
    double complex L = a1 + w * b1;
    double err = cabs(a3 + w * b3 - L);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double U = pow((double)p, 0.25) * cabs(L) / (M_PI * eta2(d));
    printf("%.0f %.12g %.3g %.6f\n", round(U), cabs(L), err, (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec));
    return 0;
}
