/*
 * miura_c34_verify.c
 *
 * Exhaustive affine-point count for the published C_3^4 example over GF(2^8):
 *
 *   y^3 + alpha^101 y = x^4 + alpha^29 x^2 + alpha^18 x + 1
 *
 * GF(256) is represented with the polynomial
 *   z^8 + z^4 + z^3 + z^2 + 1 (0x11d), alpha=z.
 *
 * This checks the point count for this explicit equation only. It does not
 * certify arbitrary Miura C_ab curves or construct an AG code.
 */
#include <stdio.h>
#include <stdlib.h>

#define GF_POLY 0x11dU

static unsigned gf_mul(unsigned a, unsigned b)
{
    unsigned r = 0;
    while (b) {
        if (b & 1U) r ^= a;
        b >>= 1;
        a <<= 1;
        if (a & 0x100U) a ^= GF_POLY;
    }
    return r & 0xffU;
}

static unsigned gf_pow(unsigned a, unsigned e)
{
    unsigned r = 1;
    while (e) {
        if (e & 1U) r = gf_mul(r, a);
        a = gf_mul(a, a);
        e >>= 1;
    }
    return r;
}

static int primitive_alpha(void)
{
    unsigned x = 1, i;
    unsigned char seen[256] = {0};
    for (i = 0; i < 255; ++i) {
        if (x == 0 || seen[x]) return 0;
        seen[x] = 1;
        x = gf_mul(x, 2);
    }
    return x == 1;
}

int main(void)
{
    const unsigned alpha = 2;
    const unsigned c101 = gf_pow(alpha, 101);
    const unsigned c29 = gf_pow(alpha, 29);
    const unsigned c18 = gf_pow(alpha, 18);
    unsigned x, y;
    unsigned long points = 0;

    if (!primitive_alpha()) {
        fputs("GF(256) polynomial/primitive-element check failed.\n", stderr);
        return 1;
    }

    for (x = 0; x < 256; ++x) {
        unsigned x2 = gf_mul(x, x);
        unsigned x4 = gf_mul(x2, x2);
        unsigned rhs = x4 ^ gf_mul(c29, x2) ^ gf_mul(c18, x) ^ 1U;

        for (y = 0; y < 256; ++y) {
            unsigned y2 = gf_mul(y, y);
            unsigned y3 = gf_mul(y2, y);
            unsigned lhs = y3 ^ gf_mul(c101, y);
            if (lhs == rhs) ++points;
        }
    }

    printf("field=GF(256) polynomial=0x11d alpha=0x02\n");
    printf("curve: y^3 + alpha^101*y = x^4 + alpha^29*x^2 + alpha^18*x + 1\n");
    printf("affine_rational_points=%lu\n", points);
    printf("projective_rational_points_including_P_infinity=%lu\n", points + 1UL);

    if (points != 352UL) {
        fprintf(stderr, "Unexpected point count: expected 352, got %lu.\n", points);
        return 1;
    }
    puts("Miura C_3^4 explicit-curve point-count check: PASS");
    return 0;
}
