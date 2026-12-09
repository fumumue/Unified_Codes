#include "uc_gf.h"

#include <stddef.h>
#include <string.h>

static int valid_ctx(const uc_gf_ctx *ctx)
{
    return ctx != NULL && ctx->initialized != 0;
}

uc_gf_elem uc_gf_add(uc_gf_elem a, uc_gf_elem b)
{
    return (uc_gf_elem)(a ^ b);
}

int uc_gf_init(uc_gf_ctx *ctx, unsigned m, unsigned poly)
{
    unsigned size, order, x, i;

    if (ctx == NULL) {
        return -1;
    }
    memset(ctx, 0, sizeof(*ctx));

    if (m == 0 || m > UC_GF_MAX_M) {
        return -1;
    }

    size = 1u << m;
    order = size - 1u;

    /* Require a degree-m polynomial with constant term 1. */
    if ((poly & size) == 0u || (poly >> (m + 1u)) != 0u ||
        (poly & 1u) == 0u) {
        return -1;
    }

    ctx->m = m;
    ctx->size = size;
    ctx->order = order;
    ctx->primitive_poly = poly;

    x = 1u;
    for (i = 0; i < order; ++i) {
        if (x == 0u || x >= size) {
            memset(ctx, 0, sizeof(*ctx));
            return -1;
        }
        /* Repetition before order elements means alpha is not primitive. */
        if (i != 0u && x == 1u) {
            memset(ctx, 0, sizeof(*ctx));
            return -1;
        }

        ctx->exp[i] = (uc_gf_elem)x;
        ctx->log[x] = (uc_gf_elem)i;

        x <<= 1;
        if ((x & size) != 0u) {
            x ^= poly;
        }
    }

    if (x != 1u) {
        memset(ctx, 0, sizeof(*ctx));
        return -1;
    }

    for (i = order; i < 2u * order + 4u; ++i) {
        ctx->exp[i] = ctx->exp[i - order];
    }
    ctx->log[0] = 0;
    ctx->initialized = 1;
    return 0;
}

int uc_gf_mul(const uc_gf_ctx *ctx, uc_gf_elem a, uc_gf_elem b,
              uc_gf_elem *out)
{
    if (!valid_ctx(ctx) || out == NULL || a >= ctx->size || b >= ctx->size) {
        return -1;
    }
    *out = (a == 0u || b == 0u)
         ? 0u
         : ctx->exp[(unsigned)ctx->log[a] + (unsigned)ctx->log[b]];
    return 0;
}

int uc_gf_inv(const uc_gf_ctx *ctx, uc_gf_elem a, uc_gf_elem *out)
{
    if (!valid_ctx(ctx) || out == NULL || a == 0u || a >= ctx->size) {
        return -1;
    }
    *out = ctx->exp[ctx->order - (unsigned)ctx->log[a]];
    return 0;
}

int uc_gf_div(const uc_gf_ctx *ctx, uc_gf_elem a, uc_gf_elem b,
              uc_gf_elem *out)
{
    unsigned e;

    if (!valid_ctx(ctx) || out == NULL || a >= ctx->size ||
        b == 0u || b >= ctx->size) {
        return -1;
    }
    if (a == 0u) {
        *out = 0u;
        return 0;
    }

    e = (unsigned)ctx->log[a] + ctx->order -
        (unsigned)ctx->log[b];
    *out = ctx->exp[e % ctx->order];
    return 0;
}

int uc_gf_pow(const uc_gf_ctx *ctx, uc_gf_elem a, int exponent,
              uc_gf_elem *out)
{
    int e;
    unsigned loga;

    if (!valid_ctx(ctx) || out == NULL || a >= ctx->size) {
        return -1;
    }
    if (exponent == 0) {
        *out = 1u;
        return 0;
    }
    if (a == 0u) {
        if (exponent < 0) {
            return -1;
        }
        *out = 0u;
        return 0;
    }

    loga = (unsigned)ctx->log[a];
    e = exponent % (int)ctx->order;
    if (e < 0) {
        e += (int)ctx->order;
    }
    *out = ctx->exp[(loga * (unsigned)e) % ctx->order];
    return 0;
}
