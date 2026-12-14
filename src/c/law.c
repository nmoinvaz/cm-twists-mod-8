/* Laws (64) and (65) in C with libpari: whether Sel₂(E_γ/K) = 0 at each prime p, and the time of each test.

   d = 11, 19, 67: (65), the spin (σϖ/𝔓) against ν_d(ϖ) of results/nu.json, ϖ a generator of a prime 𝔓 of L of
   degree 1 over p. d = 43: (64), whether x⁴ − 2x − 1 has no root mod p. The fields are set up as selmer.py does,
   outside the timing. Each test runs five times and the median time is printed.

   usage: law d nu.json p...   prints "p ok microseconds" per line, ok = 1 where the law gives Sel₂ = 0 */

#include <pari/pari.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define RUNS 5

static const char *CURVE[][3] = {{"11", "352", "-6776"}, {"19", "1824", "-77976"}, {"67", "353760", "-210408408"},
                                 {"43", "41280", "-8387064"}, {"163", "104372160", "-1066294102104"}};

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static int cmp(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* ν_d by the 7 bits of the class of ϖ at 2, read from the "d": { "bits": ±1, ... } block of nu.json */
static void read_nu(const char *path, const char *d, int nu[128])
{
    char line[256], head[32];
    int in = 0;
    FILE *f = fopen(path, "r");
    if (!f) pari_err(e_MISC, "cannot open %s", path);
    snprintf(head, sizeof head, "\"%s\": {", d);
    memset(nu, 0, 128 * sizeof(int));
    while (fgets(line, sizeof line, f)) {
        char bits[16];
        int v, k = 0;
        if (!in) { in = strstr(line, head) != NULL; continue; }
        if (strchr(line, '}')) break;
        if (sscanf(line, " \"%7[01]\": %d", bits, &v) != 2) continue;
        for (int i = 0; i < 7; i++) k = 2 * k + (bits[i] == '1');
        nu[k] = v;
    }
    fclose(f);
}

int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: law d nu.json p...\n"); return 2; }
    pari_init(1UL << 30, 0);
    const char *d = argv[1], *c4 = NULL, *c6 = NULL;
    for (size_t i = 0; i < sizeof CURVE / sizeof *CURVE; i++)
        if (!strcmp(CURVE[i][0], d)) c4 = CURVE[i][1], c6 = CURVE[i][2];
    if (!c4) { fprintf(stderr, "no curve for d = %s\n", d); return 2; }
    long cc = (atol(d) + 1) / 4;
    int quartic = !strcmp(d, "43"), nu[128];
    GEN bnf = NULL, sig = NULL, bid = NULL, even = NULL, g = NULL;

    if (quartic)
        g = gp_read_str("x^4 - 2*x - 1");
    else {
        /* L = K(E[2]) as selmer.Field builds it: the same polredabs polynomial, σ and bid */
        char setup[1024];
        snprintf(setup, sizeof setup,
                 "h = subst(polredabs(rnfequation(nfinit(t^2 - t + %ld), x^3 - 27*(%s)*x - 54*(%s))), x, y);"
                 "L = bnfinit(h, 1); w = lift(nfroots(L, x^2 - x + %ld)[1]); G = nfgaloisconj(L);"
                 "sig = 0; for(i = 1, #G, if(G[i] != y && Mod(subst(w, y, G[i]) - w, h) == 0, sig = G[i]; break));"
                 "bid = idealstar(L, idealpow(L, idealprimedec(L, 2)[1], 7), 1);"
                 "even = [i | i <- [1..#bid.cyc], bid.cyc[i] %% 2 == 0];",
                 cc, c4, c6, cc);
        gp_read_str(setup);
        bnf = gp_read_str("L");
        sig = gp_read_str("sig");
        bid = gp_read_str("bid");
        even = gp_read_str("even");
        if (lg(even) != 8) pari_err(e_MISC, "expected 7 even components, got %ld", lg(even) - 1);
        read_nu(argv[2], d, nu);
    }
    GEN nf = quartic ? NULL : bnf_get_nf(bnf);

    for (int a = 3; a < argc; a++) {
        GEN p = strtoi(argv[a]);
        double t[RUNS];
        int ok = 0;
        for (int run = 0; run < RUNS; run++) {
            pari_sp av = avma;
            double t0 = now();
            if (quartic)
                ok = FpX_nbroots(g, p) == 0;
            else {
                GEN P = NULL, prs = idealprimedec(nf, p);
                for (long i = 1; i < lg(prs) && !P; i++)
                    if (pr_get_f(gel(prs, i)) == 1) P = gel(prs, i);
                GEN w = gel(bnfisprincipal0(bnf, P, nf_GEN), 2);           /* ϖ, up to a unit */
                GEN e = nfmodpr(nf, galoisapply(nf, sig, w), nfmodprinit(nf, P));
                int spin = issquare(e) ? 1 : -1;
                GEN lg2 = ideallog(nf, w, bid);
                int k = 0;
                for (long i = 1; i <= 7; i++) k = 2 * k + mpodd(gel(lg2, itos(gel(even, i))));
                ok = spin == nu[k];
            }
            t[run] = now() - t0;
            set_avma(av);
        }
        qsort(t, RUNS, sizeof *t, cmp);
        printf("%s %d %.3f\n", argv[a], ok, 1e6 * t[RUNS / 2]);
        fflush(stdout);
    }
    pari_close();
    return 0;
}
