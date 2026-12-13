/*
 * bbgs_shortening_params.c
 * Parameter calculator for shortening a one-point BBGS dual AG code.
 *
 * This program checks parameter arithmetic only. It does NOT construct
 * the evaluation matrix, prove the shortened-coordinate rank, or decode.
 * Exact target dimension requires rank(H_T) = M + 1 - g.
 */
#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int parse_int(const char *s, const char *name, int *out) {
  char *end = NULL;
  long v;
  errno = 0;
  v = strtol(s, &end, 10);
  if (errno || !end || *end || v < 0 || v > INT_MAX) {
    fprintf(stderr, "invalid %s: %s\n", name, s);
    return -1;
  }
  *out = (int)v;
  return 0;
}

static void usage(const char *argv0) {
  printf("Usage: %s [--n FULL_LENGTH] [--g GENUS] [--len SHORT_LENGTH] "
         "[--k SHORT_DIMENSION] [--bits SYMBOL_BITS]\n", argv0);
  puts("Defaults: BBGS(q=4,a=1,b=2) over GF(64): n=1009, g=123; "
       "target [336,31] over GF(64).\n"
       "The binary expansion then has length 2016 and dimension 186.");
}

int main(int argc, char **argv) {
  int n = 1009, g = 123, ns = 336, ks = 31, bits = 6;
  for (int i = 1; i < argc; ++i) {
    if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
      usage(argv[0]);
      return 0;
    }
    if (i + 1 >= argc) {
      fprintf(stderr, "missing value for %s\n", argv[i]);
      return 2;
    }
    int *dst = NULL;
    if (!strcmp(argv[i], "--n")) dst = &n;
    else if (!strcmp(argv[i], "--g")) dst = &g;
    else if (!strcmp(argv[i], "--len")) dst = &ns;
    else if (!strcmp(argv[i], "--k")) dst = &ks;
    else if (!strcmp(argv[i], "--bits")) dst = &bits;
    else {
      fprintf(stderr, "unknown option: %s\n", argv[i]);
      return 2;
    }
    const char *option = argv[i];
    const char *value = argv[i + 1];
    if (parse_int(value, option, dst) != 0) return 2;
    ++i;
  }
  if (n <= 0 || g < 0 || ns <= 0 || ns > n || ks <= 0 ||
      bits <= 0 || bits > 30) {
    fprintf(stderr, "require n>0, 0<=g, 0<len<=n, k>0, 1<=bits<=30\n");
    return 2;
  }

  /* Shortening s coordinates reduces length by s and, if independent,
     dimension by the same amount. */
  const int s = n - ns;
  const long long kp = (long long)ks + s;
  const long long M = (long long)n + g - 1 - kp;
  if (kp > n || M < 0 || M > INT_MAX) {
    fprintf(stderr, "no feasible parent dimension / divisor degree\n");
    return 1;
  }
  const long long r = M + 1 - g;
  const long long d = M - 2LL * g + 2;
  const long long t = d > 0 ? (d - 1) / 2 : -1;

  puts("# BBGS shortening parameter calculation (theory only)");
  printf("# parent BBGS code: [n=%d, k=%lld] over GF(2^%d)\n", n, kp, bits);
  printf("# shortened coordinates: s=%d; remaining length=%d\n", s, ns);
  printf("# target dimension: k=%d symbols (%d binary bits)\n", ks, ks * bits);
  printf("# one-point divisor degree M=%lld; genus g=%d\n", M, g);
  printf("# dim L(MP) by Riemann-Roch = M+1-g = %lld\n", r);
  printf("# parent dimension from n-dimL = %lld\n", (long long)n-r);
  printf("# designed-distance lower bound d >= M-2g+2 = %lld\n", d);
  printf("# guaranteed symbol-error radius from this bound = %lld\n", t);
  printf("# binary expansion: N=%d, K=%d, rate=%.9f\n",
         ns * bits, ks * bits, (double)ks / ns);
  printf("# binary Hamming-distance lower bound: d_bin >= %lld; t_bin >= %lld\n",
         d, t);

  puts("\n# Required verification conditions:");
  printf("# 1. Riemann-Roch range M >= 2g-1: %s\n",
         M >= 2LL * g - 1 ? "PASS" : "FAIL");
  printf("# 2. FR-VOTE size condition n > M+g: %s (n=%d, M+g=%lld)\n",
         n > M + g ? "PASS" : "FAIL", n, M + g);
  printf("# 3. Rank of restricted parity-check matrix H_T must be %lld.\n", r);
  printf("#    If rank(H_T)=%lld, shortened dimension is exactly %d.\n", r, ks);
  puts("#    This program does not compute that rank; it must be checked from the actual BBGS evaluation matrix.");
  puts("# 4. Decoder test must pad the shortened received word with zeros at the s removed coordinates,");
  puts("#    then run the parent-length decoder; injected errors must be restricted to the retained coordinates.");

  if (M < 2LL * g - 1 || n <= M + g || d <= 0) return 1;
  return 0;
}
