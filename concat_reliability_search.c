/*
 * concat_reliability_search.c
 * Search a catalogue of inner/outer code candidates for a two-level
 * concatenated code under an iid BSC, using guaranteed-distance BDD.
 * C99, portable; probabilities are evaluated in log2 domain.
 *
 * Catalogue format (whitespace separated; blank lines and # comments OK):
 *   I  family  n_bits  k_bits  guaranteed_distance
 *   O  family  m       n_symbols  k_symbols  guaranteed_distance
 *
 * An outer GF(2^m) symbol is mapped to an inner binary [n_bits,m,d_i] code.
 * Every inner block beyond its guaranteed BDD radius is conservatively
 * counted as one outer-symbol error. The outer BDD fails iff errors >
 * floor((d_o-1)/2). Independent BSC bits imply iid inner-block outcomes.
 *
 * This screens supplied code candidates; it does NOT construct codes,
 * prove catalogue distances, model algebraic decoders beyond their
 * guaranteed radius, or assess cryptographic attack resistance.
 */
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_CANDIDATES 4096
#define MAX_LINE 512
#define LN2 0.693147180559945309417232121458176568

typedef struct {
    char family[80];
    unsigned n, k, d;
} Inner;
typedef struct {
    char family[80];
    unsigned m, n, k, d;
} Outer;

static double logadd2(double a, double b)
{
    double hi, lo;
    if (a == -HUGE_VAL) return b;
    if (b == -HUGE_VAL) return a;
    hi = a > b ? a : b;
    lo = a > b ? b : a;
    if (lo - hi < -60.0) return hi;
    return hi + log1p(exp((lo - hi) * LN2)) / LN2;
}

/* P[Bin(n,p) > t], supplied as log2(p), without probability underflow. */
static double binom_upper_log2_from_logp(unsigned n, unsigned t, double lp)
{
    unsigned j;
    double lq, term, sum = -HUGE_VAL;
    if (t >= n || lp == -HUGE_VAL) return -HUGE_VAL;
    if (lp >= 0.0) return 0.0;
    lq = log1p(-exp(lp * LN2)) / LN2;
    term = (double)n * lq;
    for (j = 0; j <= t; ++j)
        term += log((double)(n-j) / (double)(j+1U)) / LN2 + lp - lq;
    for (j = t+1U; j <= n; ++j) {
        sum = logadd2(sum, term);
        if (j < n)
            term += log((double)(n-j) / (double)(j+1U)) / LN2 + lp - lq;
    }
    return sum > 0.0 ? 0.0 : sum;
}

static double binom_upper_log2(unsigned n, unsigned t, double p)
{
    if (p == 0.0) return -HUGE_VAL;
    if (p == 1.0) return 0.0;
    return binom_upper_log2_from_logp(n, t, log(p) / LN2);
}

static int parse_d(const char *s, double *v)
{
    char *end;
    double x;
    errno = 0;
    x = strtod(s, &end);
    if (errno || end == s || *end || !isfinite(x)) return 0;
    *v = x;
    return 1;
}

static int load_catalog(const char *path, Inner *ins, size_t *ni,
                        Outer *outs, size_t *no)
{
    FILE *fp = fopen(path, "r");
    char line[MAX_LINE], kind[8], name[80], extra;
    unsigned a,b,c,d;
    if (!fp) { perror(path); return 0; }
    *ni = *no = 0;
    while (fgets(line, sizeof(line), fp)) {
        char *p = line;
        while (isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;
        if (sscanf(p, "%7s", kind) != 1) continue;
        if (!strcmp(kind, "I")) {
            if (sscanf(p, "%7s %79s %u %u %u %c", kind,name,&a,&b,&c,&extra) != 5 ||
                *ni >= MAX_CANDIDATES || a == 0 || b == 0 || b > a ||
                c == 0 || c > a-b+1U) {
                fprintf(stderr, "Invalid inner catalogue row: %s", line); fclose(fp); return 0;
            }
            strcpy(ins[*ni].family,name); ins[*ni].n=a; ins[*ni].k=b; ins[*ni].d=c; ++*ni;
        } else if (!strcmp(kind, "O")) {
            if (sscanf(p, "%7s %79s %u %u %u %u %c", kind,name,&a,&b,&c,&d,&extra) != 6 ||
                *no >= MAX_CANDIDATES || a == 0 || b == 0 || c == 0 || c > b ||
                d == 0 || d > b-c+1U) {
                fprintf(stderr, "Invalid outer catalogue row: %s", line); fclose(fp); return 0;
            }
            strcpy(outs[*no].family,name); outs[*no].m=a; outs[*no].n=b; outs[*no].k=c; outs[*no].d=d; ++*no;
        } else {
            fprintf(stderr, "Unknown catalogue row type: %s", line); fclose(fp); return 0;
        }
    }
    if (ferror(fp)) { perror("catalogue read"); fclose(fp); return 0; }
    fclose(fp);
    if (*ni == 0 || *no == 0) {
        fputs("Catalogue must contain at least one I row and one O row.\n", stderr); return 0;
    }
    return 1;
}

static void usage(const char *p)
{
    printf("Usage: %s --catalog FILE --p BSC_PROB --target-log2 NEGATIVE [--min-rate R]\n", p);
    puts("\nCatalogue rows:");
    puts("  I family n_bits k_bits guaranteed_distance");
    puts("  O family m n_symbols k_symbols guaranteed_distance");
    puts("\nExample:");
    puts("  ./concat_reliability_search --catalog codes.txt --p 0.01 --target-log2 -128 --min-rate 0.05");
    puts("\nThe outer field is GF(2^m), and m must equal the inner binary dimension.");
    puts("Only guaranteed distances are accepted; no distance is inferred from n,k.");
}

int main(int argc, char **argv)
{
    const char *catalog = NULL;
    double p = -1.0, target = 0.0, min_rate = 0.0;
    int have_target = 0, i;
    Inner *ins;
    Outer *outs;
    size_t ni, no, x, y, found = 0;
    double best_rate = -1.0;

    for (i=1; i<argc; ++i) {
        if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) { usage(argv[0]); return 0; }
        if (i+1 >= argc) { fprintf(stderr,"Missing value for %s\n",argv[i]); return 2; }
        if (!strcmp(argv[i], "--catalog")) catalog = argv[++i];
        else if (!strcmp(argv[i], "--p")) { if (!parse_d(argv[++i],&p) || p<0.0 || p>0.5) return 2; }
        else if (!strcmp(argv[i], "--target-log2")) { if (!parse_d(argv[++i],&target) || target>0.0) return 2; have_target=1; }
        else if (!strcmp(argv[i], "--min-rate")) { if (!parse_d(argv[++i],&min_rate) || min_rate<0.0 || min_rate>1.0) return 2; }
        else { fprintf(stderr,"Unknown option: %s\n",argv[i]); usage(argv[0]); return 2; }
    }
    if (!catalog || p<0.0 || !have_target) { usage(argv[0]); return 2; }

    ins = (Inner *)calloc(MAX_CANDIDATES,sizeof(*ins));
    outs = (Outer *)calloc(MAX_CANDIDATES,sizeof(*outs));
    if (!ins || !outs) { fputs("Out of memory.\n",stderr); free(ins); free(outs); return 1; }
    if (!load_catalog(catalog,ins,&ni,outs,&no)) { free(ins); free(outs); return 2; }

    printf("Model: iid BSC p=%.12g; inner strict BDD; outer strict BDD\n",p);
    printf("Requirement: log2(DFR upper bound) <= %.6f; minimum rate >= %.6f\n",target,min_rate);
    puts("Inner failures beyond guaranteed radius are conservatively counted as outer-symbol errors.");
    puts("No cryptographic attack-cost or code-construction proof is performed.\n");
    puts("inner_family inner[n,k,d] outer_family GF(2^m)[n,k,d] t_i t_o log2(P_inner) log2(DFR_bound) rate total_bits");

    for (x=0; x<ni; ++x) {
        unsigned ti = (ins[x].d-1U)/2U;
        double lpi = binom_upper_log2(ins[x].n,ti,p);
        for (y=0; y<no; ++y) {
            unsigned to;
            double ld, rate;
            unsigned long long total_bits;
            if (outs[y].m != ins[x].k) continue;
            to = (outs[y].d-1U)/2U;
            ld = binom_upper_log2_from_logp(outs[y].n,to,lpi);
            rate = ((double)ins[x].k * (double)outs[y].k) /
                   ((double)ins[x].n * (double)outs[y].n);
            if (rate + 1e-15 < min_rate || ld > target) continue;
            total_bits = (unsigned long long)ins[x].n * (unsigned long long)outs[y].n;
            ++found;
            if (rate > best_rate) best_rate = rate;
            printf("%-14s [%u,%u,%u] %-14s GF(2^%u)[%u,%u,%u] %u %u %.6f %.6f %.8f %llu\n",
                   ins[x].family,ins[x].n,ins[x].k,ins[x].d,
                   outs[y].family,outs[y].m,outs[y].n,outs[y].k,outs[y].d,
                   ti,to,lpi,ld,rate,total_bits);
        }
    }
    if (!found) puts("NO CANDIDATE: no catalogue pair meets both the rate and DFR constraints.");
    else printf("\nCandidates: %lu; best rate: %.8f\n",(unsigned long)found,best_rate);
    free(ins); free(outs);
    return found ? 0 : 1;
}
