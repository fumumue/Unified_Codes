/*
 * concat_param_enum.c
 * Enumerate concatenated-code parameters matching the RMRS reference exactly:
 *   N=2016, K=186, outer alphabet GF(64), 6 information bits/symbol.
 *
 * Outer code: RS[n_o,31] over GF(64), d_o=n_o-30.
 * Inner choices:
 *   RMRS: RM(1,5) [32,6,16].
 *   Golay: a 6-dimensional subcode of extended Golay [24,12,8], zero-padded
 *          to each admissible inner length n_i >= 24.
 *   Goppa: a 6-dimensional subcode of binary Goppa(n_i, GF(2^r), degree t),
 *          where the conservative dimension bound n_i-r*t >= 6 holds.
 *          For t=1, support must avoid the unique root, so n_i < 2^r.
 *
 * Guaranteed concatenated bound: d >= d_o*d_i; guaranteed BDD radius
 * floor((d-1)/2). Goppa d_i >= 2t+1 and Patterson radius t.
 * Golay d_i >= 8 and parent Golay decoder radius 3.
 *
 * Prange estimate (optional) is generic only; it ignores code structure and
 * modern ISD improvements. No DFR is estimated by this program.
 *
 * Build:
 *   cc -O2 -std=c11 -Wall -Wextra -Werror -pedantic concat_param_enum.c -lm -o concat_param_enum
 * Examples:
 *   ./concat_param_enum
 *   ./concat_param_enum --family goppa
 *   ./concat_param_enum --family golay --csv
 *   ./concat_param_enum --weight 200
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define TOTAL_N 2016
#define TOTAL_K 186
#define OUTER_K 31
#define SYMBOL_BITS 6
#define MAX_FIELD_M 12

typedef struct {
    const char *family;
    int inner_n, outer_n, outer_d;
    int inner_d, inner_t, field_m, dimension_bound;
    int concat_d, concat_t;
} Candidate;

static double log2_choose(int n, int k) {
    if (k < 0 || k > n) return -INFINITY;
    return (lgamma((double)n + 1.0) - lgamma((double)k + 1.0)
          - lgamma((double)(n-k) + 1.0)) / log(2.0);
}

static double prange_log2(int n, int k, int w) {
    if (w < 0 || w > n-k) return INFINITY;
    return log2_choose(n,w) - log2_choose(n-k,w);
}

static int ceil_log2_int(int x) {
    int m=0, v=1;
    while (v < x && m < 30) { v <<= 1; ++m; }
    return m;
}

static void emit(const Candidate *c, int csv) {
    if (csv) {
        printf("%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
          c->family,c->outer_n,OUTER_K,c->inner_n,SYMBOL_BITS,
          c->field_m,c->inner_t,c->dimension_bound,c->inner_d,
          c->concat_d,c->concat_t);
    } else if (!strcmp(c->family,"GOPPA")) {
        printf("%-6s RS[%d,%d] GF(64) | inner n=%d,k=6 Goppa GF(2^%d),deg=%d",
          c->family,c->outer_n,OUTER_K,c->inner_n,c->field_m,c->inner_t);
        printf(" | k_bound=%d,d_i>=%d | d_concat>=%d,t_guaranteed>=%d\n",
          c->dimension_bound,c->inner_d,c->concat_d,c->concat_t);
    } else {
        printf("%-6s RS[%d,%d] GF(64) | inner [%d,6,d>=%d]",
          c->family,c->outer_n,OUTER_K,c->inner_n,c->inner_d);
        printf(" | d_concat>=%d,t_guaranteed>=%d\n",c->concat_d,c->concat_t);
    }
}

static int family_selected(const char *want, const char *got) {
    return !strcmp(want,"all")
        || (!strcmp(want,"rm") && !strcmp(got,"RM"))
        || (!strcmp(want,"golay") && !strcmp(got,"GOLAY"))
        || (!strcmp(want,"goppa") && !strcmp(got,"GOPPA"));
}

static int candidate_cmp(const void *aa, const void *bb) {
    const Candidate *a=(const Candidate *)aa, *b=(const Candidate *)bb;
    if (a->concat_t != b->concat_t) return b->concat_t-a->concat_t;
    if (a->concat_d != b->concat_d) return b->concat_d-a->concat_d;
    if (a->inner_n != b->inner_n) return a->inner_n-b->inner_n;
    if (a->field_m != b->field_m) return a->field_m-b->field_m;
    return a->inner_t-b->inner_t;
}

int main(int argc, char **argv) {
    const char *family="all";
    int csv=0, weight=-1, count=0;
    int ni;
    Candidate candidates[2048];

    for (int a=1;a<argc;++a) {
        if (!strcmp(argv[a],"--family") && a+1<argc) family=argv[++a];
        else if (!strcmp(argv[a],"--csv")) csv=1;
        else if (!strcmp(argv[a],"--weight") && a+1<argc) {
            char *e=NULL; long v=strtol(argv[++a],&e,10);
            if (!e || *e || v<0 || v>TOTAL_N) { fprintf(stderr,"bad --weight\n"); return 2; }
            weight=(int)v;
        } else if (!strcmp(argv[a],"--help") || !strcmp(argv[a],"-h")) {
            puts("usage: concat_param_enum [--family all|rm|golay|goppa] [--csv] [--weight w]");
            return 0;
        } else { fprintf(stderr,"unknown option: %s\n",argv[a]); return 2; }
    }
    if (strcmp(family,"all") && strcmp(family,"rm") && strcmp(family,"golay") && strcmp(family,"goppa")) {
        fprintf(stderr,"--family must be all, rm, golay, or goppa\n"); return 2;
    }
    if (csv) puts("family,outer_n,outer_k,inner_n,inner_k,field_m,goppa_t,goppa_k_lower,inner_d_lower,concat_d_lower,concat_t_lower");
    else {
        puts("Matched target: binary [N,K]=[2016,186], rate=0.092261905");
        puts("Outer RS has k=31 over GF(64); inner information dimension is 6 bits.");
        puts("All listed distance and correction values are guaranteed lower bounds.");
        puts("family  outer / inner parameters | distance and guaranteed correction radius");
    }

    for (ni=24;ni<=TOTAL_N;++ni) {
        int no;
        if (TOTAL_N%ni) continue;
        no=TOTAL_N/ni;
        if (no<OUTER_K || no>63) continue;

        if (ni==32 && no==63 && family_selected(family,"RM")) {
            Candidate c={"RM",ni,no,no-OUTER_K+1,16,0,0,6,
                         (no-OUTER_K+1)*16,((no-OUTER_K+1)*16-1)/2};
            if (count < (int)(sizeof(candidates)/sizeof(candidates[0]))) candidates[count++] = c;
        }
        if (ni>=24 && family_selected(family,"GOLAY")) {
            Candidate c={"GOLAY",ni,no,no-OUTER_K+1,8,3,0,12,
                         (no-OUTER_K+1)*8,((no-OUTER_K+1)*8-1)/2};
            if (count < (int)(sizeof(candidates)/sizeof(candidates[0]))) candidates[count++] = c;
        }
        if (family_selected(family,"GOPPA")) {
            int r0=ceil_log2_int(ni);
            for (int r=r0;r<=MAX_FIELD_M;++r) {
                int max_t=(ni-6)/r;
                for (int t=1;t<=max_t;++t) {
                    int field_size=1<<r;
                    int kbound=ni-r*t;
                    if (t==1 && ni>=field_size) continue;
                    if (kbound<6) continue;
                    Candidate c={"GOPPA",ni,no,no-OUTER_K+1,2*t+1,t,r,kbound,
                      (no-OUTER_K+1)*(2*t+1),((no-OUTER_K+1)*(2*t+1)-1)/2};
                    if (count < (int)(sizeof(candidates)/sizeof(candidates[0]))) candidates[count++] = c;
                }
            }
        }
    }

    qsort(candidates,(size_t)count,sizeof(candidates[0]),candidate_cmp);
    for (int j=0;j<count;++j) emit(&candidates[j],csv);

    if (!csv) {
        printf("\nCandidates listed: %d\n",count);
        printf("RMRS reference: [2016,186], d=528, guaranteed t=263.\n");
        puts("Caution: Goppa k_bound=n_i-r*t is a sufficient lower bound, not exact dimension.");
        puts("A 6D subcode exists if the actual dimension is at least 6; the bound certifies this.");
        puts("Golay uses a 6D subcode of [24,12,8], zero-padded to inner length n_i.");
        puts("This is a parameter/distance enumerator, not a codec or DFR simulator.");
    }
    if (weight>=0 && !csv) {
        double v=prange_log2(TOTAL_N,TOTAL_K,weight);
        printf("\nGeneric Prange baseline for [2016,186], weight %d: ",weight);
        if (isfinite(v)) printf("log2(expected trials)=%.6f bits\n",v);
        else puts("not applicable under the simple Prange expression");
        puts("Same value for every listed candidate at the same [N,K] and weight.");
    }
    return 0;
}
