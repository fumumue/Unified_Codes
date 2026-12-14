/*
 * hermitian_goppa_shortening_search.c
 *
 * Theoretical parameter search for:
 *   binary Goppa inner code over GF(2^12)
 *   Hermitian one-point AG outer code over GF(2^12) = GF(64^2)
 *
 * The outer code is shortened by imposing zero conditions at removed
 * evaluation positions. The residual divisor degree is "a".
 *
 * This program does NOT construct the Goppa polynomial, evaluation points,
 * generator/parity-check matrices, or run a decoder. It evaluates conservative
 * designed-distance / guaranteed-radius DFR upper bounds only.
 */
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#define FIELD_M 12U
#define FIELD_SIZE 4096U
#define HERMITE_Q 64U
#define HERMITE_G 2016U
#define HERMITE_N 262144U
#define MAX_RESULTS 200U
#define MAX_WORK 200000000ULL

typedef struct {
    unsigned ni, t, ki;
    unsigned no, removed, a, ko, d;
    unsigned long long N, K;
    double logdfr, rate;
} Candidate;

static Candidate best[MAX_RESULTS];
static unsigned nbest, topn = 20;
static unsigned long long found;
static unsigned long long work;
static double target = -128.0;
static int sort_rate = 1;

static int parse_u(const char *s, unsigned *v) {
    char *e;
    unsigned long x;
    errno = 0;
    x = strtoul(s, &e, 10);
    if (errno || e == s || *e || x > UINT_MAX) return 0;
    *v = (unsigned)x;
    return 1;
}
static int parse_d(const char *s, double *v) {
    char *e;
    double x;
    errno = 0;
    x = strtod(s, &e);
    if (errno || e == s || *e || !isfinite(x)) return 0;
    *v = x;
    return 1;
}
static double logadd2(double x, double y) {
    double hi, lo;
    if (x == -HUGE_VAL) return y;
    if (y == -HUGE_VAL) return x;
    hi = x > y ? x : y;
    lo = x > y ? y : x;
    if (lo - hi < -60.0) return hi;
    return hi + log1p(exp((lo - hi) * 0.69314718055994530942)) /
                    0.69314718055994530942;
}

/* Return log2(P[Bin(n,p) > t]); no underflow for very small probabilities. */
static double binom_tail(unsigned n, unsigned t, double p) {
    unsigned j;
    double lp, lq, term, sum;
    if (t >= n || p <= 0.0) return -HUGE_VAL;
    if (p >= 1.0) return 0.0;
    lp = log(p) / log(2.0);
    lq = log1p(-p) / log(2.0);
    term = (double)n * lq;
    for (j = 1; j <= t + 1U; ++j)
        term += log((double)(n - j + 1U) / (double)j) / log(2.0)
                + lp - lq;
    sum = term;
    for (j = t + 2U; j <= n; ++j) {
        term += log((double)(n - j + 1U) / (double)j) / log(2.0)
                + lp - lq;
        sum = logadd2(sum, term);
    }
    return sum > 0.0 ? 0.0 : sum;
}

/* Build tail[r] = log2(P[Bin(n,p)>r]) for every r in O(n). */
static int binom_tail_table(unsigned n, double logp, double *tail) {
    double *pmf, lp, lq, z;
    unsigned j;
    if (n > 262144U) return 0;
    pmf = (double *)malloc(((size_t)n + 1U) * sizeof(double));
    if (!pmf) return 0;
    if (logp == -HUGE_VAL) {
        for (j = 0; j <= n; ++j) pmf[j] = -HUGE_VAL;
    } else if (logp >= 0.0) {
        for (j = 0; j <= n; ++j) pmf[j] = -HUGE_VAL;
        pmf[n] = 0.0;
    } else {
        lp = logp;
        z = exp(logp * log(2.0));
        lq = z < 1e-300 ? 0.0 : log1p(-z) / log(2.0);
        pmf[0] = (double)n * lq;
        for (j = 1; j <= n; ++j)
            pmf[j] = pmf[j-1U]
                   + log((double)(n-j+1U)/(double)j)/log(2.0)
                   + lp - lq;
    }
    z = -HUGE_VAL;
    tail[n] = -HUGE_VAL;
    for (j = n; j > 0; --j) {
        z = logadd2(z, pmf[j]);
        tail[j-1U] = z;
    }
    free(pmf);
    return 1;
}

static double rate_of(const Candidate *c) {
    return (double)c->K / (double)c->N;
}
static int better(const Candidate *a, const Candidate *b) {
    if (sort_rate) {
        if (a->rate > b->rate) return 1;
        if (a->rate < b->rate) return 0;
        return a->logdfr < b->logdfr;
    }
    if (a->logdfr < b->logdfr) return 1;
    if (a->logdfr > b->logdfr) return 0;
    return a->rate > b->rate;
}
static void keep_candidate(Candidate c) {
    unsigned i, worst = 0;
    if (c.logdfr > target) return;
    ++found;
    if (nbest < topn && nbest < MAX_RESULTS) {
        best[nbest++] = c;
        return;
    }
    if (!nbest) return;
    for (i = 1; i < nbest; ++i)
        if (better(&best[worst], &best[i])) worst = i;
    if (better(&c, &best[worst])) best[worst] = c;
}
static void sort_results(void) {
    unsigned i, j;
    for (i = 0; i < nbest; ++i)
        for (j = i + 1U; j < nbest; ++j)
            if (better(&best[j], &best[i])) {
                Candidate t = best[i]; best[i] = best[j]; best[j] = t;
            }
}
static void usage(const char *p) {
    printf("Usage: %s --channel-p P [options]\n", p);
    puts("Fixed construction: Hermitian over GF(4096), q=64, g=2016, n_full=262144.");
    puts("  --channel-p P          BSC bit error probability (required)");
    puts("  --target-log2 X        require log2(DFR upper bound) <= X (default -128)");
    puts("  --inner-n-min N        inner Goppa support length minimum (default 4096)");
    puts("  --inner-n-max N        inner Goppa support length maximum (default 4096)");
    puts("  --inner-n-step N       inner length step (default 1)");
    puts("  --inner-t-min T        Goppa degree minimum (default 1)");
    puts("  --inner-t-max T        Goppa degree maximum (default 300)");
    puts("  --inner-t-step T       Goppa degree step (default 1)");
    puts("  --outer-n-min N        retained Hermitian evaluation positions (default 8192)");
    puts("  --outer-n-max N        retained Hermitian evaluation positions (default 8192)");
    puts("  --outer-n-step N       outer length step (default 1)");
    puts("  --outer-a-step A       residual divisor degree step (default 1)");
    puts("  --top N                retain/display at most N candidates (default 20)");
    puts("  --sort rate|dfr        sort by rate (default) or DFR");
    puts("  --help                 show this help");
    puts("Inner admissibility uses k_i >= n_i - 12*t >= 12.");
    puts("Outer shortening: s=n_full-n_outer; residual degree a=M-s.");
    puts("Then k_o >= a+1-g and d_o >= n_outer-a (designed bounds).");
}
int main(int argc, char **argv) {
    unsigned ni0=4096, ni1=4096, nis=1, t0=1, t1=300, ts=1;
    unsigned no0=8192, no1=8192, nos=1, as=1;
    unsigned i, j, n, t, a, step, outer_step;
    double p=-1.0;
    int havep=0;
    for (i=1; i<(unsigned)argc; ++i) {
        const char *v;
        if (!strcmp(argv[i],"--help") || !strcmp(argv[i],"-h")) {
            usage(argv[0]); return 0;
        } else if (i+1U >= (unsigned)argc) {
            fprintf(stderr,"Missing value for %s\n",argv[i]); return 2;
        } else {
            v=argv[++i];
            if (!strcmp(argv[i-1],"--channel-p")) { if(!parse_d(v,&p)) return 2; havep=1; }
            else if (!strcmp(argv[i-1],"--target-log2")) { if(!parse_d(v,&target)||target>0.0) return 2; }
            else if (!strcmp(argv[i-1],"--inner-n-min")) { if(!parse_u(v,&ni0)) return 2; }
            else if (!strcmp(argv[i-1],"--inner-n-max")) { if(!parse_u(v,&ni1)) return 2; }
            else if (!strcmp(argv[i-1],"--inner-n-step")) { if(!parse_u(v,&nis)) return 2; }
            else if (!strcmp(argv[i-1],"--inner-t-min")) { if(!parse_u(v,&t0)) return 2; }
            else if (!strcmp(argv[i-1],"--inner-t-max")) { if(!parse_u(v,&t1)) return 2; }
            else if (!strcmp(argv[i-1],"--inner-t-step")) { if(!parse_u(v,&ts)) return 2; }
            else if (!strcmp(argv[i-1],"--outer-n-min")) { if(!parse_u(v,&no0)) return 2; }
            else if (!strcmp(argv[i-1],"--outer-n-max")) { if(!parse_u(v,&no1)) return 2; }
            else if (!strcmp(argv[i-1],"--outer-n-step")) { if(!parse_u(v,&nos)) return 2; }
            else if (!strcmp(argv[i-1],"--outer-a-step")) { if(!parse_u(v,&as)) return 2; }
            else if (!strcmp(argv[i-1],"--top")) { if(!parse_u(v,&topn)) return 2; }
            else if (!strcmp(argv[i-1],"--sort")) {
                if(!strcmp(v,"rate")) sort_rate=1;
                else if(!strcmp(v,"dfr")) sort_rate=0;
                else { fputs("--sort must be rate or dfr\n",stderr); return 2; }
            } else { fprintf(stderr,"Unknown option: %s\n",argv[i-1]); return 2; }
        }
    }
    if (!havep || p<0.0 || p>0.5 || !nis || !ts || !nos || !as ||
        !topn || topn>MAX_RESULTS || ni0<2 || ni0>ni1 || ni1>FIELD_SIZE ||
        t0<1 || t0>t1 || t1>FIELD_SIZE/2U || no0>no1 ||
        no0<2U*HERMITE_G-1U || no1>HERMITE_N || !no1) {
        fputs("Invalid parameters; see --help.\n",stderr); return 2;
    }
    printf("# construction=Binary-Goppa-inner x Hermitian-outer\n");
    printf("# field=GF(2^12)=GF(4096); Hermitian q=64; genus=%u; full_evaluation_length=%u\n",
           HERMITE_G,HERMITE_N);
    printf("# channel=BSC p=%.12g; target_log2_DFR<=%.12g\n",p,target);
    puts("# inner model: binary Goppa [n_i, k_i>=n_i-12t, d_i>=2t+1], Patterson guaranteed radius t");
    puts("# outer shortening: remove s=n_full-n_o positions; impose zero conditions there");
    puts("# residual divisor degree a; k_o>=a+1-g (valid for a>2g-2), d_o>=n_o-a");
    puts("# DFR is an iid-block, strict-BDD upper bound; no decoder is executed.");
    puts("rank,inner_n,goppa_t,inner_k_lower,inner_d_lower,outer_n,outer_shortened_positions,residual_divisor_degree,outer_k_lower,outer_d_lower,binary_N,binary_K_lower,d_concat_lower,log2_DFR_upper,rate");
    for (n=ni0; n<=ni1; n+=nis) {
        for (t=t0; t<=t1; t+=ts) {
            unsigned long long mt=(unsigned long long)FIELD_M*t;
            unsigned ki, di;
            double lp;
            if ((unsigned long long)n < mt+12ULL) continue;
            ki=n-(unsigned)mt;
            di=2U*t+1U;
            lp=binom_tail(n,t,p);
            for (j=no0; j<=no1; j+=nos) {
                double *tail;
                unsigned amin=2U*HERMITE_G-1U;
                unsigned amax=j-1U;
                unsigned removed=HERMITE_N-j;
                if (amin>amax) continue;
                if (work+(unsigned long long)j > MAX_WORK) {
                    fputs("# search stopped at computational work limit; narrow ranges\n",stderr);
                    goto finished;
                }
                work += j;
                tail=(double *)malloc(((size_t)j+1U)*sizeof(double));
                if (!tail) { fputs("out of memory\n",stderr); return 1; }
                if (!binom_tail_table(j,lp,tail)) { free(tail); return 1; }
                for (a=amin; a<=amax; a+=as) {
                    unsigned ko=a+1U-HERMITE_G;
                    unsigned d=j-a;
                    unsigned radius=(d-1U)/2U;
                    Candidate c;
                    if (ko==0 || d==0) continue;
                    c.ni=n; c.t=t; c.ki=ki;
                    c.no=j; c.removed=removed; c.a=a; c.ko=ko; c.d=d;
                    c.N=(unsigned long long)n*j;
                    c.K=12ULL*ko;
                    c.logdfr=tail[radius];
                    c.rate=rate_of(&c);
                    keep_candidate(c);
                    if (UINT_MAX-a<as) break;
                }
                free(tail);
                if (UINT_MAX-j<nos) break;
            }
            if (UINT_MAX-t<ts) break;
        }
        if (UINT_MAX-n<nis) break;
    }
finished:
    sort_results();
    for (i=0; i<nbest; ++i) {
        Candidate *c=&best[i];
        printf("%u,%u,%u,%u,>=%u,%u,%u,%u,%u,>=%u,%llu,%llu,>=%llu,%.12g,%.12g\n",
               i+1U,c->ni,c->t,c->ki,c->di,c->no,c->removed,c->a,c->ko,c->d,
               c->N,c->K,(unsigned long long)c->di*c->d,c->logdfr,c->rate);
    }
    fprintf(stderr,"evaluated_work=%llu; candidates_meeting_target=%u\n",work,nbest);
    if (!nbest) puts("# no candidates meet the requested DFR and dimension bounds");
    puts("# CAUTION: inner k_i is only the Goppa lower bound; actual dimension/rank is not constructed.");
    puts("# CAUTION: outer k_o and d_o are Riemann-Roch/designed-distance lower bounds, not measured ranks.");
    puts("# The 12-bit inner embedding is conditional on an actual 12-dimensional subcode and a chosen basis.");
    puts("# Inner n_i is a Goppa support length, not coordinate shortening of a fixed parent code.");
    puts("# Outer shortening imposes zeros at removed evaluation positions; divisor degree is reduced by their count.");
    return 0;
}
