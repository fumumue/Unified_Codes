/*
 * bbgs_goppa_param_search.c
 * Parameter-only search for a BBGS outer code concatenated with a
 * shortened binary Goppa inner code.
 *
 * C99. No encoder, decoder, random-number generator, or cryptographic
 * security estimator is included.
 *
 * Model:
 *   - Outer code is over GF(2^m), with supplied [n_o,k_o,d_o].
 *   - Inner binary Goppa code uses a support of N0 coordinates and a
 *     degree-t polynomial over GF(2^m).
 *   - Full-rank parity-check model: k_parent = N0 - m*t.
 *   - Shorten k_parent-m information coordinates, obtaining [n_i,m],
 *     where n_i = m*(t+1).
 *   - Patterson's guaranteed correction radius is t.
 *   - Outer bounded-distance radius is floor((d_o-1)/2).
 *
 * If the total channel-error weight E across all inner blocks satisfies
 *   E < (t+1)*(floor((d_o-1)/2)+1),
 * then at most floor(E/(t+1)) inner blocks can exceed radius t.
 * Thus the outer decoder corrects all resulting block errors, regardless
 * of how the E errors are distributed. The bounded-weight DFR bound is 0.
 *
 * If the inequality is not met, this program reports NOT_CERTIFIED; it
 * does not claim DFR=1 and does not invent a probability distribution.
 * The actual Goppa parity-check rank and supplied outer distance must be
 * independently verified for a concrete code.
 */
#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int parse_u32(const char *s, unsigned *out)
{
    char *end;
    unsigned long v;
    errno = 0;
    v = strtoul(s, &end, 10);
    if (errno || end == s || *end != '\0' || v > 0xffffffffUL) return 0;
    *out = (unsigned)v;
    return 1;
}

static void usage(const char *prog)
{
    printf("Usage: %s --m M --outer-n N --outer-k K --outer-d D --error-weight E [options]\n", prog);
    puts("\nRequired:");
    puts("  --m M              Outer field is GF(2^M); inner dimension is M bits.");
    puts("  --outer-n N        BBGS outer length in symbols.");
    puts("  --outer-k K        BBGS outer dimension in symbols.");
    puts("  --outer-d D        Proven lower bound on outer minimum distance.");
    puts("  --error-weight E   Upper bound on total binary channel-error weight.");
    puts("\nOptional:");
    puts("  --support-n N      Parent Goppa support length (default: 2^M-1).");
    puts("  --min-t T          Minimum Goppa degree to search (default: 1).");
    puts("  --max-t T          Maximum Goppa degree (default: support-n/M - 1).");
    puts("  --csv              Emit machine-readable CSV rows.");
    puts("  --help             Show this help.");
    puts("\nThe search assumes binary parity-check rank M*T and shortens the parent");
    puts("code to inner dimension M. It reports a deterministic bounded-weight");
    puts("guarantee, not an iid-BSC or HQC-Model-2 probability estimate.");
    puts("Example:");
    printf("  %s --m 9 --outer-n 6111 --outer-k 4072 --outer-d 15 --error-weight 385 --support-n 511\n", prog);
}

int main(int argc, char **argv)
{
    unsigned m = 0, on = 0, ok = 0, od = 0, errors = 0;
    unsigned support = 0, min_t = 1, max_t = 0;
    int have_m = 0, have_on = 0, have_ok = 0, have_od = 0;
    int have_e = 0, have_support = 0, csv = 0;
    unsigned t, to, best_t = 0, feasible = 0;
    double best_rate = -1.0;
    int i;

    for (i = 1; i < argc; ++i) {
        unsigned *dst = NULL;
        if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
            usage(argv[0]); return 0;
        }
        if (!strcmp(argv[i], "--csv")) { csv = 1; continue; }
        if (i + 1 >= argc) {
            fprintf(stderr, "Missing value for %s\n", argv[i]); return 2;
        }
        if (!strcmp(argv[i], "--m")) { dst = &m; have_m = 1; }
        else if (!strcmp(argv[i], "--outer-n")) { dst = &on; have_on = 1; }
        else if (!strcmp(argv[i], "--outer-k")) { dst = &ok; have_ok = 1; }
        else if (!strcmp(argv[i], "--outer-d")) { dst = &od; have_od = 1; }
        else if (!strcmp(argv[i], "--error-weight")) { dst = &errors; have_e = 1; }
        else if (!strcmp(argv[i], "--support-n")) { dst = &support; have_support = 1; }
        else if (!strcmp(argv[i], "--min-t")) dst = &min_t;
        else if (!strcmp(argv[i], "--max-t")) dst = &max_t;
        else { fprintf(stderr, "Unknown option: %s\n", argv[i]); usage(argv[0]); return 2; }
        if (!parse_u32(argv[++i], dst)) {
            fprintf(stderr, "Invalid unsigned integer for %s\n", argv[i-1]); return 2;
        }
    }

    if (!have_m || !have_on || !have_ok || !have_od || !have_e ||
        m == 0 || m > 16 || on == 0 || ok == 0 || ok > on ||
        od == 0 || od > on - ok + 1U || min_t == 0) {
        fputs("Invalid/missing parameters. Require 1<=M<=16, 1<=K<=N, and 1<=D<=N-K+1.\n", stderr);
        return 2;
    }
    if (!have_support) support = (1U << m) - 1U;
    if (support == 0 || support > 65535U || support <= m) {
        fputs("Invalid support length (must be in 1..65535 and greater than M).\n", stderr);
        return 2;
    }
    to = (od - 1U) / 2U;
    if (max_t == 0) max_t = support / m - 1U;
    if (min_t > max_t) {
        fputs("Empty Goppa-degree search interval.\n", stderr); return 2;
    }

    if (!csv) {
        printf("BBGS outer: GF(2^%u) [%u,%u], supplied d >= %u; t_outer=%u\n", m,on,ok,od,to);
        printf("Binary Goppa parent support N0=%u; total error-weight bound E=%u\n",support,errors);
        puts("Model: parent binary rank = m*t; shorten to inner dimension m; Patterson radius t.");
        puts("Guarantee: at most floor(E/(t+1)) inner blocks can exceed the inner radius.");
        puts("Outer BDD corrects at most floor((d_outer-1)/2) block errors.");
        puts("NOTE: supplied d_outer and full-rank parity-check assumption require independent verification.\n");
        puts("t parent_k shortening inner[n,k] max_E_certified log2_DFR_bound rate total_N total_K status");
    } else {
        puts("m,outer_n,outer_k,outer_d,support_n,goppa_t,parent_k,shortening,inner_n,inner_k,inner_radius,outer_radius,max_E_certified,log2_DFR_bound,rate,total_N,total_K,status");
    }

    for (t = min_t; t <= max_t; ++t) {
        unsigned long long mt = (unsigned long long)m * t;
        unsigned parent_k, shorten, ni;
        unsigned long long max_e, N, K;
        double rate;
        int certified;
        if (mt >= support) break;
        parent_k = support - (unsigned)mt;
        if (parent_k < m) continue;
        shorten = parent_k - m;
        ni = support - shorten;
        max_e = (unsigned long long)(to + 1U) * (unsigned long long)(t + 1U) - 1ULL;
        certified = (unsigned long long)errors <= max_e;
        N = (unsigned long long)ni * (unsigned long long)on;
        K = (unsigned long long)m * (unsigned long long)ok;
        rate = (double)K / (double)N;
        if (certified) {
            ++feasible;
            if (best_t == 0 || rate > best_rate) { best_t = t; best_rate = rate; }
        }
        if (csv) {
            printf("%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%u,%llu,%s,%.12g,%llu,%llu,%s\n",
                   m,on,ok,od,support,t,parent_k,shorten,ni,m,t,to,max_e,
                   certified ? "-inf" : "0",rate,N,K,certified ? "CERTIFIED" : "NOT_CERTIFIED");
        } else {
            printf("%u %u %u %u [%u,%u] %llu %s %.10g %llu %llu %s\n",
                   t,parent_k,shorten,ni,ni,m,max_e,
                   certified ? "-inf" : "0",rate,N,K,
                   certified ? "CERTIFIED" : "NOT_CERTIFIED");
        }
        if (t == UINT_MAX) break;
    }

    if (!csv) {
        if (feasible) {
            unsigned long long best_n = (unsigned long long)m * (best_t + 1ULL) * on;
            unsigned long long best_k = (unsigned long long)m * ok;
            printf("\nCertified candidates: %u\n", feasible);
            printf("Best rate: t=%u, rate=%.12g, N=%llu, K=%llu; bounded-weight DFR upper bound = 0\n",
                   best_t,best_rate,best_n,best_k);
        } else {
            puts("\nNo candidate meets the deterministic total-weight guarantee.");
            puts("This is NOT a proof that decoding fails; only that this worst-case bound cannot certify it.");
        }
    }
    return feasible ? 0 : 1;
}
