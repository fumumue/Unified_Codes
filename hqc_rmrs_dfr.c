/*
 * hqc_rmrs_dfr.c
 *
 * Theoretical DFR upper-bound and parameter search for the HQC-style
 * concatenated code: duplicated RM(1,7) inner code + shortened RS outer code.
 *
 * DFR model: HQC Specification v5.1, Section 6.1, Model 1.
 * - Compute p* from fixed-weight (n, omega, omega_r, omega_e).
 * - Use Proposition 6.1.4 (improved duplicated-RM upper bound).
 * - Use Theorem 6.1 (binomial outer-RS upper bound).
 *
 * This is NOT the refined correlated Model 2 used for the v5.1 headline
 * parameter-set DFR values. It is a reproducible Model-1 upper-bound tool.
 *
 * C99; no dynamic allocation; intended to remain small and portable.
 */
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LN2 0.69314718055994530942
#define LOG2_255 7.994353436858858
#define LOG2_HALF_C255_2 13.983038123631024
#define MAX_N 1000000U
#define MAX_R 16U
#define RS_MAX 255U

static double logadd2(double a, double b)
{
    double hi, lo, d;
    if (a == -HUGE_VAL) return b;
    if (b == -HUGE_VAL) return a;
    hi = (a > b) ? a : b;
    lo = (a > b) ? b : a;
    d = lo - hi;
    if (d < -60.0) return hi;
    return hi + log1p(exp2(d)) / LN2;
}

static double logchoose2(unsigned n, int k)
{
    if (k < 0 || (unsigned)k > n) return -HUGE_VAL;
    if (k == 0 || (unsigned)k == n) return 0.0;
    return (lgamma((double)n + 1.0)
          - lgamma((double)k + 1.0)
          - lgamma((double)(n - (unsigned)k) + 1.0)) / LN2;
}

static int parse_u32(const char *s, unsigned *v)
{
    char *end;
    unsigned long x;
    errno = 0;
    x = strtoul(s, &end, 10);
    if (errno || end == s || *end || x > 0xffffffffUL) return 0;
    *v = (unsigned)x;
    return 1;
}

static int parse_preset(const char *s, unsigned *n, unsigned *w,
                        unsigned *wr, unsigned *we, unsigned *sec)
{
    if (!strcmp(s, "hqc1")) {
        *n = 17669U; *w = 67U; *wr = 76U; *we = 76U; *sec = 128U;
    } else if (!strcmp(s, "hqc3")) {
        *n = 35851U; *w = 101U; *wr = 114U; *we = 114U; *sec = 192U;
    } else if (!strcmp(s, "hqc5")) {
        *n = 57637U; *w = 132U; *wr = 150U; *we = 150U; *sec = 256U;
    } else return 0;
    return 1;
}

/* Proposition 6.1.1: parity probability of a fixed-weight cyclic product. */
static double product_parity_probability(unsigned n, unsigned w, unsigned wr)
{
    unsigned j, lo, hi;
    double den, sum = -HUGE_VAL;
    lo = (wr > n - w) ? wr - (n - w) : 0U;
    hi = (w < wr) ? w : wr;
    den = logchoose2(n, (int)wr);
    for (j = lo; j <= hi; ++j) {
        if (j & 1U) {
            double x = logchoose2(w, (int)j)
                     + logchoose2(n - w, (int)(wr - j)) - den;
            sum = logadd2(sum, x);
        }
    }
    if (sum == -HUGE_VAL) return 0.0;
    return exp2(sum);
}

/* Proposition 6.1.2: marginal bit error probability p*. */
static double compute_pstar(unsigned n, unsigned w, unsigned wr, unsigned we)
{
    double pt = product_parity_probability(n, w, wr);
    double a = 2.0 * pt * (1.0 - pt);
    double b = (1.0 - pt) * (1.0 - pt) + pt * pt;
    double q = (double)we / (double)n;
    return a * (1.0 - q) + b * q;
}

/*
 * Proposition 6.1.4. Log2 of the improved upper bound for the inner
 * duplicated RM(1,7) code. Multiplicity r gives n=128r and d=64r.
 */
static double inner_dfr_log2(unsigned r, double p)
{
    unsigned d = 64U * r, n = 128U * r;
    unsigned h = d / 2U, omega, j;
    double lp, lq, total = -HUGE_VAL;

    if (p <= 0.0) return -HUGE_VAL;
    if (p >= 1.0) p = 0.0; /* all-one error is itself an RM codeword */
    if (p > 0.5) p = 1.0 - p;
    if (p <= 0.0) return -HUGE_VAL;
    lp = log2(p);
    lq = log2(1.0 - p);

    for (omega = h; omega <= n; ++omega) {
        double a1 = -HUGE_VAL, a2 = -HUGE_VAL, a3 = -HUGE_VAL;
        double loga, cap, term;
        int k;

        k = (int)omega - (int)h;
        if (k >= 0 && k <= (int)d)
            a1 = log2(127.5) + logchoose2(d, (int)h)
               + logchoose2(d, k);

        for (j = h + 1U; j <= d; ++j) {
            k = (int)omega - (int)j;
            if (k >= 0 && k <= (int)d) {
                double x = LOG2_255 + logchoose2(d, (int)j)
                         + logchoose2(d, k);
                a2 = logadd2(a2, x);
            }
        }

        for (j = 0U; j <= h; ++j) {
            k = (int)omega - (int)d + (int)j;
            if (k >= 0 && k <= (int)h) {
                double x = 3.0 * logchoose2(h, (int)j)
                         + logchoose2(h, k);
                a3 = logadd2(a3, x);
            }
        }
        if (a3 != -HUGE_VAL) a3 += LOG2_HALF_C255_2;

        cap = logchoose2(n, (int)omega);
        loga = logadd2(logadd2(a1, a2), a3);
        if (loga > cap) loga = cap;
        term = loga + (double)omega * lp + (double)(n - omega) * lq;
        total = logadd2(total, term);
    }
    if (total > 0.0) total = 0.0;
    return total;
}

/* Theorem 6.1: outer RS failure bound, returned as log2(DFR). */
static double outer_dfr_log2(unsigned n, unsigned k, double log_pi)
{
    unsigned t = (n - k) / 2U, l;
    double lp, lq, total = -HUGE_VAL;
    if (log_pi == -HUGE_VAL) return -HUGE_VAL;
    if (log_pi >= 0.0) return 0.0;
    lp = log_pi;
    /* For tiny pi, exp2(lp) may underflow; then log2(1-pi) is 0. */
    lq = (lp < -1070.0) ? 0.0 : log1p(-exp2(lp)) / LN2;
    for (l = t + 1U; l <= n; ++l) {
        double x = logchoose2(n, (int)l) + (double)l * lp
                 + (double)(n - l) * lq;
        total = logadd2(total, x);
    }
    if (total > 0.0) total = 0.0;
    return total;
}

static unsigned long estimate_ram(unsigned n1, unsigned r)
{
    /* Planning model: full RMRS bitstream + RS symbol input/output + scratch. */
    return (unsigned long)n1 * 16UL * (unsigned long)r
         + (unsigned long)n1 * 2UL + 768UL;
}

static unsigned long estimate_ops(unsigned n1, unsigned r)
{
    /* Relative work estimate, not a measured cycle count. */
    return (unsigned long)n1 * (896UL + 128UL * (unsigned long)r);
}

static void usage(const char *p)
{
    printf("Usage: %s [options]\n", p);
    puts("  --preset hqc1|hqc3|hqc5  Fixed-weight starting profile (default hqc1)\n"
         "  --n N                    Ambient QC vector length\n"
         "  --omega W                Weight of x and y\n"
         "  --omega-r WR             Weight of r1 and r2\n"
         "  --omega-e WE             Weight of e (default: omega-r)\n"
         "  --security-bits B        Message/security size: 128, 192, or 256\n"
         "  --target-dfr BITS        Require DFR <= 2^(-BITS), default 128\n"
         "  --ram-kb KB              RAM budget for the planning model, default 1024\n"
         "  --max-r R                Maximum RM duplication, 1..16, default 8\n"
         "  --reference              Print machine-readable baseline for concat_dfr\n"
         "  --pstar-only             Print p* for a preset without parameter optimization\n"
         "  --help                   Show this help\n\n"
         "The program searches RS[n1,k1] over GF(256), k1=security-bits/8,\n"
         "and duplicated RM(1,7) multiplicity r. It reports a Model-1 upper bound.\n"
         "RAM and operation figures are planning estimates, not measured target usage.");
}

int main(int argc, char **argv)
{
    unsigned n = 17669U, w = 67U, wr = 76U, we = 76U;
    unsigned security = 128U, target = 128U, ram_kb = 1024U, max_r = 8U;
    unsigned k1, r, n1;
    double pstar;
    int i, found = 0, we_set = 0, reference_output = 0, pstar_only = 0, level_baseline = 0;
    unsigned best_n1 = 0U, best_r = 0U;
    double best_logdfr = 0.0, best_logpi = 0.0;
    unsigned long best_ram = 0UL, best_ops = 0UL;
    unsigned best_dist = 0U;

    for (i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
            usage(argv[0]); return 0;
        } else if (!strcmp(argv[i], "--preset") && i + 1 < argc) {
            if (!parse_preset(argv[++i], &n, &w, &wr, &we, &security)) {
                fprintf(stderr, "Unknown preset: %s\n", argv[i]); return 2;
            }
        } else if (!strcmp(argv[i], "--n") && i + 1 < argc) {
            if (!parse_u32(argv[++i], &n)) return 2;
        } else if (!strcmp(argv[i], "--omega") && i + 1 < argc) {
            if (!parse_u32(argv[++i], &w)) return 2;
        } else if (!strcmp(argv[i], "--omega-r") && i + 1 < argc) {
            if (!parse_u32(argv[++i], &wr)) return 2;
        } else if (!strcmp(argv[i], "--omega-e") && i + 1 < argc) {
            if (!parse_u32(argv[++i], &we)) return 2;
            we_set = 1;
        } else if (!strcmp(argv[i], "--security-bits") && i + 1 < argc) {
            if (!parse_u32(argv[++i], &security)) return 2;
        } else if (!strcmp(argv[i], "--target-dfr") && i + 1 < argc) {
            if (!parse_u32(argv[++i], &target)) return 2;
        } else if (!strcmp(argv[i], "--ram-kb") && i + 1 < argc) {
            if (!parse_u32(argv[++i], &ram_kb)) return 2;
        } else if (!strcmp(argv[i], "--reference")) {
            reference_output = 1;
        } else if (!strcmp(argv[i], "--pstar-only")) {
            pstar_only = 1;
        } else if (!strcmp(argv[i], "--level-baseline")) {
            level_baseline = 1;
        } else if (!strcmp(argv[i], "--max-r") && i + 1 < argc) {
            if (!parse_u32(argv[++i], &max_r)) return 2;
        } else {
            fprintf(stderr, "Unknown or incomplete option: %s\n", argv[i]);
            usage(argv[0]); return 2;
        }
    }

    if (!we_set) we = wr;
    if (n == 0U || n > MAX_N || w > n || wr > n || we > n ||
        w > 1000U || wr > 1000U || we > 1000U ||
        security == 0U || security % 8U != 0U ||
        security / 8U >= RS_MAX || target == 0U || target > 10000U ||
        ram_kb == 0U || ram_kb > 1048575U || max_r == 0U || max_r > MAX_R) {
        fputs("Invalid parameter range. Check n/weights/security/target/RAM/max-r.\n", stderr);
        return 2;
    }
    k1 = security / 8U;
    pstar = compute_pstar(n, w, wr, we);
    if (pstar_only) {
        printf("PSTAR pstar=%.17g\n", pstar);
        return 0;
    }
    if (level_baseline) {
        unsigned n1, k1, repeat;
        double inner_log2, total_log2;
        const char *level;
        if (n == 17669U && w == 67U && wr == 76U && we == 76U) {
            level = "hqc1"; n1 = 46U; k1 = 16U; repeat = 3U;
        } else if (n == 35851U && w == 101U && wr == 114U && we == 114U) {
            level = "hqc3"; n1 = 56U; k1 = 24U; repeat = 5U;
        } else if (n == 57637U && w == 132U && wr == 150U && we == 150U) {
            level = "hqc5"; n1 = 90U; k1 = 32U; repeat = 5U;
        } else {
            fputs("--level-baseline requires an unmodified --preset hqc1|hqc3|hqc5 profile.\n", stderr);
            return 2;
        }
        inner_log2 = inner_dfr_log2(repeat, pstar);
        total_log2 = outer_dfr_log2(n1, k1, inner_log2);
        puts("HQC v5.1 Model-1 official-parameter baseline");
        printf("Level: %s\n", level);
        printf("Channel coordinate error probability p* = %.17g\n", pstar);
        printf("Inner duplicated RM(1,7): [%u,8,%u], multiplicity=%u\n",
               128U * repeat, 64U * repeat, repeat);
        printf("Inner DFR upper bound: 2^(%.12g)\n", inner_log2);
        printf("Outer shortened RS: [%u,%u,%u] over GF(256)\n",
               n1, k1, n1 - k1 + 1U);
        printf("Outer correction radius: %u symbol errors\n", (n1 - k1) / 2U);
        printf("Concatenated block length: %u bits\n", n1 * 128U * repeat);
        printf("Message dimension: %u bits\n", 8U * k1);
        printf("Code rate: %.12g\n", (double)(8U * k1) / (double)(n1 * 128U * repeat));
        printf("Model-1 total DFR upper bound: 2^(%.12g)\n", total_log2);
        printf("LEVEL_REFERENCE level=%s pstar=%.17g inner_log2_dfr=%.17g outer_n=%u outer_k=%u rm_repeat=%u log2_dfr=%.17g\n",
               level, pstar, inner_log2, n1, k1, repeat, total_log2);
        puts("Caution: this is the HQC v5.1 Model-1 bound, not the refined correlated Model-2 headline DFR.");
        return 0;
    }

    puts("HQC-RMRS theoretical DFR search (HQC v5.1 Model 1)");
    printf("Error model: n=%u, omega=%u, omega_r=%u, omega_e=%u\n", n, w, wr, we);
    printf("Derived coordinate error probability p* = %.12g\n", pstar);
    printf("RS message dimension k1=%u symbols (%u bits), target DFR <= 2^(-%u)\n",
           k1, security, target);
    printf("RAM budget (planning estimate) = %u KiB; RM multiplicity 1..%u\n",
           ram_kb, max_r);
    puts("\nSearching shortened RS [n1,k1] over GF(256), n1<=255 ...");

    for (r = 1U; r <= max_r; ++r) {
        double logpi = inner_dfr_log2(r, pstar);
        for (n1 = k1 + 1U; n1 <= RS_MAX; ++n1) {
            double logdfr = outer_dfr_log2(n1, k1, logpi);
            unsigned long mem = estimate_ram(n1, r);
            unsigned long ops = estimate_ops(n1, r);
            unsigned dist = (n1 - k1 + 1U) * 64U * r;
            if (logdfr <= -(double)target && mem <= (unsigned long)ram_kb * 1024UL) {
                if (!found || n1 * r < best_n1 * best_r ||
                    (n1 * r == best_n1 * best_r && ops < best_ops)) {
                    found = 1;
                    best_n1 = n1; best_r = r; best_logdfr = logdfr; best_logpi = logpi;
                    best_ram = mem; best_ops = ops; best_dist = dist;
                }
            }
        }
    }

    if (!found) {
        puts("No candidate satisfies both the requested DFR and RAM budget.");
        puts("Try increasing --ram-kb / --max-r, or revise the target and error weights.");
        return 1;
    }

    puts("\nBest candidate (maximum code rate among candidates meeting the limits):");
    printf("  Inner code             duplicated RM(1,7), r=%u, [n2=%u,k2=8,d2=%u]\n",
           best_r, 128U * best_r, 64U * best_r);
    printf("  Inner RM DFR upper bound 2^(%.6f)\n", best_logpi);
    printf("  Outer code             shortened RS[n1=%u,k1=%u,d1=%u] over GF(256)\n",
           best_n1, k1, best_n1 - k1 + 1U);
    printf("  RS correction radius   t1=%u symbol errors\n", (best_n1 - k1) / 2U);
    printf("  Concatenated length    %u bits\n", best_n1 * 128U * best_r);
    printf("  Message dimension      %u bits\n", security);
    printf("  Minimum-distance bound %u\n", best_dist);
    printf("  Code rate              %.8f\n", (double)security / (double)(best_n1 * 128U * best_r));
    printf("  DFR upper bound         2^(%.6f)\n", best_logdfr);
    printf("  RAM planning estimate   %lu bytes\n", best_ram);
    printf("  Relative work estimate  %lu units (not CPU cycles)\n", best_ops);
    if (reference_output) {
        printf("REFERENCE pstar=%.17g log2_dfr=%.17g rs_n=%u rm_r=%u\n",
               pstar, best_logdfr, best_n1, best_r);
    }
    puts("\nCaution: Model 1 assumes independent coordinates after replacing the exact error distribution by BSC(p*). The official v5.1 headline DFR values use the refined correlated Model 2. This tool does not certify cryptographic security or actual X68000 runtime/memory fit.");
    return 0;
}
