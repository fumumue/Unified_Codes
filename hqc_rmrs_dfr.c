#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * HQC-style RMRS DFR estimate under an explicitly simplified model:
 *   - each bit is independently wrong with probability p;
 *   - each RM(1,m) block is declared failed when its error weight exceeds
 *     the unique-decoding radius floor((d-1)/2) = 2^(m-2)-1;
 *   - RM block failures are independent and are treated as RS symbol errors;
 *   - the outer RS decoder fails when more than floor((n-k)/2) symbols fail.
 *
 * This is a binomial model calculator, not a complete HQC specification-level
 * DFR/security analysis. In particular it does not model HQC's fixed-weight
 * secret/error distributions or implementation-specific decoder behavior.
 */

static int parse_u32(const char *text, unsigned *out)
{
    char *end = NULL;
    unsigned long value;
    errno = 0;
    value = strtoul(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0' || value > 0xffffffffUL)
        return 0;
    *out = (unsigned)value;
    return 1;
}

static int parse_probability(const char *text, long double *out)
{
    char *end = NULL;
    long double value;
    errno = 0;
    value = strtold(text, &end);
    if (errno != 0 || end == text || *end != '\0' || !isfinite(value) ||
        value < 0.0L || value > 1.0L)
        return 0;
    *out = value;
    return 1;
}

/* Return P[X > cutoff] for X ~ Binomial(n, p). */
static long double binomial_upper_tail(unsigned n, unsigned cutoff,
                                       long double p)
{
    unsigned first, i;
    long double log_term, term, sum;

    if (cutoff >= n || p == 0.0L)
        return 0.0L;
    if (p == 1.0L)
        return 1.0L;

    first = cutoff + 1U;
    log_term = lgammal((long double)n + 1.0L)
             - lgammal((long double)first + 1.0L)
             - lgammal((long double)(n - first) + 1.0L)
             + (long double)first * logl(p)
             + (long double)(n - first) * log1pl(-p);
    term = expl(log_term);
    sum = term;

    /* Advance adjacent binomial probabilities without recomputing factorials. */
    for (i = first; i < n; ++i) {
        term *= ((long double)(n - i) / (long double)(i + 1U))
              * (p / (1.0L - p));
        sum += term;
    }
    if (sum > 1.0L)
        return 1.0L;
    return sum;
}

static void print_probability(const char *label, long double value)
{
    if (value == 0.0L)
        printf("%-28s 0 (underflow or exact zero)\n", label);
    else
        printf("%-28s %.12Le  (log10 = %.6Lf)\n", label, value,
               log10l(value));
}

static void usage(const char *program)
{
    printf("Usage: %s --p BIT_ERROR_PROBABILITY [options]\n", program);
    puts("Options:\n"
         "  --m M          Inner code RM(1,M), 2 <= M <= 20 (default: 7)\n"
         "  --rs-n N       Outer RS code length (default: 255)\n"
         "  --rs-k K       Outer RS dimension (default: 223)\n"
         "  --p P          Independent bit error probability, 0 <= P <= 1\n"
         "  --help         Show this help\n\n"
         "Example: ./hqc_rmrs_dfr --m 7 --rs-n 255 --rs-k 223 --p 0.01\n\n"
         "The result uses an iid-binomial approximation; see README_HQC_DFR_ja.md.");
}

int main(int argc, char **argv)
{
    unsigned m = 7U, rs_n = 255U, rs_k = 223U;
    unsigned inner_n, inner_t, outer_t;
    long double p = -1.0L, inner_dfr, overall_dfr;
    int i;

    for (i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            usage(argv[0]);
            return 0;
        } else if (strcmp(argv[i], "--p") == 0 && i + 1 < argc) {
            if (!parse_probability(argv[++i], &p)) {
                fprintf(stderr, "Invalid probability: %s\n", argv[i]);
                return 2;
            }
        } else if (strcmp(argv[i], "--m") == 0 && i + 1 < argc) {
            if (!parse_u32(argv[++i], &m)) {
                fprintf(stderr, "Invalid RM parameter: %s\n", argv[i]);
                return 2;
            }
        } else if (strcmp(argv[i], "--rs-n") == 0 && i + 1 < argc) {
            if (!parse_u32(argv[++i], &rs_n)) {
                fprintf(stderr, "Invalid RS length: %s\n", argv[i]);
                return 2;
            }
        } else if (strcmp(argv[i], "--rs-k") == 0 && i + 1 < argc) {
            if (!parse_u32(argv[++i], &rs_k)) {
                fprintf(stderr, "Invalid RS dimension: %s\n", argv[i]);
                return 2;
            }
        } else {
            fprintf(stderr, "Unknown or incomplete option: %s\n", argv[i]);
            usage(argv[0]);
            return 2;
        }
    }

    if (p < 0.0L) {
        fputs("--p is required.\n", stderr);
        usage(argv[0]);
        return 2;
    }
    if (m < 2U || m > 20U) {
        fputs("--m must be between 2 and 20.\n", stderr);
        return 2;
    }
    if (rs_n == 0U || rs_k == 0U || rs_k > rs_n) {
        fputs("Require 1 <= --rs-k <= --rs-n.\n", stderr);
        return 2;
    }

    inner_n = 1U << m;
    inner_t = (inner_n / 2U) - 1U;
    outer_t = (rs_n - rs_k) / 2U;

    inner_dfr = binomial_upper_tail(inner_n, inner_t, p);
    overall_dfr = binomial_upper_tail(rs_n, outer_t, inner_dfr);

    puts("HQC RMRS DFR estimate (iid-binomial model)");
    printf("Inner code: RM(1,%u), n=%u, unique-decoding radius=%u\n",
           m, inner_n, inner_t);
    printf("Outer code: RS[n=%u,k=%u], symbol-error radius=%u\n",
           rs_n, rs_k, outer_t);
    printf("Input bit error probability: %.12Le\n", p);
    print_probability("RM block failure probability:", inner_dfr);
    print_probability("Concatenated RMRS DFR:", overall_dfr);
    puts("NOTE: This is a simplified iid model, not the full HQC fixed-weight DFR analysis.");
    return 0;
}
