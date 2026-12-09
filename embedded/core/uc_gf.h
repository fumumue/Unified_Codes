#ifndef UC_GF_H
#define UC_GF_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Table-based GF(2^m), with a compile-time maximum of 14 by default.
 *
 * The context owns fixed-size tables. There is no heap allocation, global
 * mutable state, POSIX dependency, or RTOS dependency in this module.
 *
 * A context is about 96 KiB at UC_GF_MAX_M=14. Do not place it on a small
 * task stack; use static storage or a deliberately managed memory region.
 */
#ifndef UC_GF_MAX_M
#define UC_GF_MAX_M 14u
#endif

#if UC_GF_MAX_M < 1u || UC_GF_MAX_M > 14u
#error "UC_GF_MAX_M must be in the range 1..14"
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

/* poly includes the x^m term; 0x13 represents x^4+x+1. */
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
