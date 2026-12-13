/*
 * concat_match_compare.c
 *
 * Compare concatenated binary codes with exactly the same outer code and
 * global (N,K) as the RMRS reference:
 *   RS[63,31] over GF(2^6) concatenated with a binary [32,6,16] inner code.
 *
 * Candidate inner codes are matched to six information bits:
 *   - RM(1,5) [32,6,16] (reference)
 *   - shortened extended Golay [24,12,8] -> [18,6,>=8], then zero-extended
 *     to length 32: [32,6,>=8]
 *   - binary Goppa [32,k0>=12,d>=9], shortened to dimension 6 and
 *     zero-extended to length 32: [32,6,>=9]
 *
 * The reported concatenated distances are guaranteed lower bounds:
 *   d_concat >= d_outer * d_inner, d_outer = 63-31+1 = 33.
 *
 * The Prange figure is only a generic random-linear-code baseline. It is
 * not a modern ISD estimate, not a security proof, and not a DFR estimate.
 *
 * Build:
 *   cc -O2 -std=c11 -Wall -Wextra -pedantic concat_match_compare.c -lm -o concat_match_compare
 * Run:
 *   ./concat_match_compare
 *   ./concat_match_compare --weight 200
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define OUTER_N 63
#define OUTER_K 31
#define OUTER_M 6
#define INNER_N 32
#define INNER_K 6

static double log2_choose(int n, int k)
{
    if (k < 0 || k > n) return -INFINITY;
    return (lgamma((double)n + 1.0)
          - lgamma((double)k + 1.0)
          - lgamma((double)(n - k) + 1.0)) / log(2.0);
}

static double prange_log2_trials(int n, int k, int w)
{
    if (w < 0 || w > n - k) return INFINITY;
    return log2_choose(n, w) - log2_choose(n - k, w);
}

static void print_candidate(const char *name, int din, int exact)
{
    const int n = OUTER_N * INNER_N;
    const int k = OUTER_K * OUTER_M;
    const int d_outer = OUTER_N - OUTER_K + 1;
    const int d_lower = d_outer * din;
    const int t_lower = (d_lower - 1) / 2;

    printf("%-20s [N,K]=[%d,%d], R=%.9f, d_concat %s %d, t_guaranteed %d\n",
           name, n, k, (double)k / (double)n,
           exact ? "=" : ">=", d_lower, t_lower);
}

int main(int argc, char **argv)
{
    int weight = -1;
    int i;

    for (i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--weight") && i + 1 < argc) {
            char *end = NULL;
            long v = strtol(argv[++i], &end, 10);
            if (!end || *end || v < 0 || v > OUTER_N * INNER_N) {
                fprintf(stderr, "invalid --weight value\n");
                return 2;
            }
            weight = (int)v;
        } else if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
            puts("usage: concat_match_compare [--weight binary_error_weight]");
            return 0;
        } else {
            fprintf(stderr, "unknown option: %s\n", argv[i]);
            return 2;
        }
    }

    printf("Matched concatenated-code comparison\n");
    printf("Outer: RS[%d,%d,%d] over GF(2^%d)\n",
           OUTER_N, OUTER_K, OUTER_N - OUTER_K + 1, OUTER_M);
    printf("Inner block: n=%d, information dimension=%d bits\n",
           INNER_N, INNER_K);
    printf("Global parameters: N=%d, K=%d, rate=%.9f\n",
           OUTER_N * INNER_N, OUTER_K * OUTER_M,
           (double)(OUTER_K * OUTER_M) /
           (double)(OUTER_N * INNER_N));
    puts("");
    puts("Guaranteed-distance comparison (bounds, not measured DFR):");
    print_candidate("RMRS reference", 16, 1);
    print_candidate("Golay-shortened", 8, 0);
    print_candidate("Goppa t=4", 9, 0);

    puts("");
    puts("Construction notes:");
    puts("- Golay: shorten [24,12,8] by six independent information coordinates");
    puts("  to [18,6,>=8], then append 14 fixed-zero coordinates.");
    puts("- Goppa: start from binary Goppa [32,k0>=12,d>=9], shorten to");
    puts("  dimension 6, then append fixed-zero coordinates to length 32.");
    puts("- Zero extension preserves dimension and minimum distance; errors in");
    puts("  those coordinates still count toward the full 32-bit block weight.");
    puts("- The exact shortened-code dimensions and decoder implementation must");
    puts("  be verified before treating these candidates as executable codecs.");

    if (weight >= 0) {
        const int n = OUTER_N * INNER_N;
        const int k = OUTER_K * OUTER_M;
        const double p = prange_log2_trials(n, k, weight);
        printf("\nGeneric Prange baseline at binary error weight w=%d:\n", weight);
        if (isfinite(p))
            printf("log2(expected information sets) = %.6f bits\n", p);
        else
            puts("not applicable for this weight under the simple Prange formula");
        puts("This value depends only on global [N,K] and w, not on the inner-code");
        puts("name. It does not account for code structure or modern ISD variants.");
    }

    return 0;
}
