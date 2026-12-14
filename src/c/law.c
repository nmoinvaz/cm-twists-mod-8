/* Laws (64) and (65) in C with libpari: whether Sel₂(E_γ/K) = 0 at each prime p, and the time of each test.

   d = 11, 19, 67: (65), the spin (σϖ/𝔓) against ν_d(ϖ) of results/nu.json, ϖ a generator of a prime 𝔓 of L of
   degree 1 over p, so f must have three roots mod p. d = 43: (64), whether x⁴ − 2x − 1 has no root mod p. The fields
   are set up as selmer.py does, outside the timing. Each test runs five times and the median time is printed.

   usage: law d nu.json p...   prints "p ok microseconds" per line, ok = 1 where the law gives Sel₂ = 0 */

#include <pari/pari.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define RUNS 5
#define CLASS_BITS 7                                                    /* the class at 𝔔 of a 𝔔-unit */

static const char *CURVE[][3] = {{"11", "352", "-6776"}, {"19", "1824", "-77976"}, {"67", "353760", "-210408408"},
                                 {"43", "41280", "-8387064"}, {"163", "104372160", "-1066294102104"}};

/* L = K(E[2]) with σ and the data at 𝔔, as selmer.Field builds them */
struct field {
    GEN bnf, nf;
    GEN sigma;                                                          /* σ(y), σ a generator of Gal(L/K) */
    GEN bid;                                                            /* (O_L/𝔔⁷)^× */
    GEN even;                                                           /* the indices of its 7 even factors */
    int nu[1 << CLASS_BITS];                                            /* ν_d by the class at 𝔔 */
};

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

/* the index of a class written as CLASS_BITS characters '0' or '1', first bit highest */
static int class_index(const char *bits)
{
    int k = 0;
    for (int i = 0; i < CLASS_BITS; i++) k = 2 * k + (bits[i] == '1');
    return k;
}

/* ν_d from the "d": { "bits": ±1, ... } block of nu.json */
static void read_nu(const char *path, const char *d, int nu[1 << CLASS_BITS])
{
    char line[256], head[32];
    int in = 0;
    FILE *f = fopen(path, "r");
    if (!f) pari_err(e_MISC, "cannot open %s", path);
    snprintf(head, sizeof head, "\"%s\": {", d);
    memset(nu, 0, (1 << CLASS_BITS) * sizeof(int));
    while (fgets(line, sizeof line, f)) {
        char bits[16];
        int v;
        if (!in) { in = strstr(line, head) != NULL; continue; }
        if (strchr(line, '}')) break;
        if (sscanf(line, " \"%7[01]\": %d", bits, &v) != 2) continue;
        nu[class_index(bits)] = v;
    }
    fclose(f);
}

/* L, σ and the data at 𝔔 for d, by the same GP steps as selmer.Field, so that the classes match nu.json */
static void field_init(struct field *L, const char *d, const char *c4, const char *c6, const char *nu_path)
{
    long norm_omega = (atol(d) + 1) / 4;                                /* ω² − ω + N(ω) = 0 */
    char setup[1024];
    snprintf(setup, sizeof setup,
             "h = subst(polredabs(rnfequation(nfinit(t^2 - t + %ld), x^3 - 27*(%s)*x - 54*(%s))), x, y);"
             "L = bnfinit(h, 1); w = lift(nfroots(L, x^2 - x + %ld)[1]); G = nfgaloisconj(L);"
             "sig = 0; for(i = 1, #G, if(G[i] != y && Mod(subst(w, y, G[i]) - w, h) == 0, sig = G[i]; break));"
             "bid = idealstar(L, idealpow(L, idealprimedec(L, 2)[1], 7), 1);"
             "even = [i | i <- [1..#bid.cyc], bid.cyc[i] %% 2 == 0];",
             norm_omega, c4, c6, norm_omega);
    gp_read_str(setup);
    L->bnf = gp_read_str("L");
    L->nf = bnf_get_nf(L->bnf);
    L->sigma = gp_read_str("sig");
    L->bid = gp_read_str("bid");
    L->even = gp_read_str("even");
    if (lg(L->even) != CLASS_BITS + 1)
        pari_err(e_MISC, "expected %d even factors, got %ld", CLASS_BITS, lg(L->even) - 1);
    read_nu(nu_path, d, L->nu);
}

/* (65): whether the spin (σϖ/𝔓) equals ν_d(ϖ) at a prime 𝔓 of degree 1 over p */
static int spin_law(const struct field *L, GEN p)
{
    GEN P = NULL, prs = idealprimedec(L->nf, p);
    for (long i = 1; i < lg(prs) && !P; i++)                            /* PARI vectors count from 1 */
        if (pr_get_f(gel(prs, i)) == 1) P = gel(prs, i);
    if (!P) pari_err(e_MISC, "f has no root mod %Ps, so (65) does not apply", p);
    GEN w = gel(bnfisprincipal0(L->bnf, P, nf_GEN), 2);                 /* ϖ, up to a unit */
    GEN e = nfmodpr(L->nf, galoisapply(L->nf, L->sigma, w), nfmodprinit(L->nf, P));
    int spin = issquare(e) ? 1 : -1;
    GEN dlog = ideallog(L->nf, w, L->bid);
    int k = 0;                                                          /* the class of ϖ at 𝔔, as class_index */
    for (long i = 1; i <= CLASS_BITS; i++) k = 2 * k + mpodd(gel(dlog, itos(gel(L->even, i))));
    return spin == L->nu[k];
}

int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: law d nu.json p...\n"); return 2; }
    pari_init(1UL << 30, 0);
    const char *d = argv[1], *c4 = NULL, *c6 = NULL;
    for (size_t i = 0; i < sizeof CURVE / sizeof *CURVE; i++)
        if (!strcmp(CURVE[i][0], d)) c4 = CURVE[i][1], c6 = CURVE[i][2];
    if (!c4) { fprintf(stderr, "no curve for d = %s\n", d); return 2; }
    int quartic = !strcmp(d, "43");
    GEN g = NULL;
    struct field L = {0};
    if (quartic)
        g = gp_read_str("x^4 - 2*x - 1");
    else
        field_init(&L, d, c4, c6, argv[2]);

    for (int a = 3; a < argc; a++) {
        GEN p = strtoi(argv[a]);
        double t[RUNS];
        int ok = 0;
        for (int run = 0; run < RUNS; run++) {
            pari_sp av = avma;
            double t0 = now();
            ok = quartic ? FpX_nbroots(g, p) == 0 : spin_law(&L, p);    /* (64) : (65) */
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
