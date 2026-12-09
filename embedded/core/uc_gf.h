#ifndef UC_GF_H
#define UC_GF_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Table-based GF(2^m), m <= 12.
 *
 * The context owns its tables: no heap allocation, global state, POSIX calls,
 * or RTOS dependency. Initialize one context before using it.
 */
#ifndef UC_GF_MAX_M
#define UC_GF_MAX_M 12u
#endif
#define UC_GF_MAX_ORDER ((1u << UC_GF_MAX_M) - 1u)
#define UC_GF_TABLE_SIZE (2u * UC_GF_MAX_ORDER + 4u)

typedef uint16_t uc_gf_elem;

typedef struct {
    unsigned m;
    unsigned size;
    unsigned order;
    unsigned primitive_poly;
    uc_gf_elem exp[UC_GF_TABLE_SIZE];
    uc_gf_elem log[1u << UC_GF_MAX_M];
    int initialized;
} uc_gf_ctx;

/* poly includes the x^m term, e.g. 0x13 for x^4+x+1. */
int uc_gf_init(uc_gf_ctx *ctx, unsigned m, unsigned poly);
uc_gf_elem uc_gf_add(uc_gf_elem a, uc_gf_elem b);
int uc_gf_mul(const uc_gf_ctx *ctx, uc_gf_elem a, uc_gf_elem b,
              uc_gf_elem *out);
int uc_gf_inv(const uc_gf_ctx *ctx, uc_gf_elem a, uc_gf_elem *out);
int uc_gf_div(const uc_gf_ctx *ctx, uc_gf_elem a, uc_gf_elem b,
              uc_gf_elem *out);
int uc_gf_pow(const uc_gf_ctx *ctx, uc_gf_elem a, int exponent,
              uc_gf_elem *out);

#ifdef __cplusplus
}
#endif

#endif
