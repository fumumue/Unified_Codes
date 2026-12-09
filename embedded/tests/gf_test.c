#include "uc_gf.h"

#include <stdio.h>

static int check_field(unsigned m, unsigned poly)
{
    uc_gf_ctx gf;
    uc_gf_elem inverse, product, left, right, xy, yx;
    unsigned x, i;
    unsigned state;

    if (uc_gf_init(&gf, m, poly) != 0) {
        fprintf(stderr, "GF(2^%u): initialization failed for poly 0x%x\n",
                m, poly);
        return 1;
    }

    /* Check every nonzero element, not merely a sample. */
    for (x = 1u; x < gf.size; ++x) {
        if (uc_gf_inv(&gf, (uc_gf_elem)x, &inverse) != 0 ||
            uc_gf_mul(&gf, (uc_gf_elem)x, inverse, &product) != 0 ||
            product != 1u) {
            fprintf(stderr, "GF(2^%u): inverse test failed at %u\n", m, x);
            return 1;
        }
    }

    /*
     * Deterministic sample checks keep the test practical on a 68000.
     * Exhaustive pair testing at m=14 would require over 268 million pairs.
     */
    state = 0x13579bdu;
    for (i = 0u; i < 1024u; ++i) {
        state = state * 1103515245u + 12345u;
        x = state & (gf.size - 1u);
        state = state * 1103515245u + 12345u;
        {
            unsigned y = state & (gf.size - 1u);
            if (uc_gf_mul(&gf, (uc_gf_elem)x, (uc_gf_elem)y, &xy) != 0 ||
                uc_gf_mul(&gf, (uc_gf_elem)y, (uc_gf_elem)x, &yx) != 0 ||
                xy != yx ||
                uc_gf_mul(&gf, (uc_gf_elem)x,
                          uc_gf_add((uc_gf_elem)y, 1u), &left) != 0 ||
                uc_gf_mul(&gf, (uc_gf_elem)x, (uc_gf_elem)y, &right) != 0 ||
                uc_gf_mul(&gf, (uc_gf_elem)x, 1u, &product) != 0) {
                return 1;
            }
            right = uc_gf_add(right, product);
            if (left != right) {
                fprintf(stderr,
                        "GF(2^%u): distributivity failed at (%u,%u)\n",
                        m, x, y);
                return 1;
            }
        }
    }

    printf("PASS: GF(2^%u), polynomial 0x%x (%u elements)\n",
           m, poly, gf.size);
    return 0;
}

int main(void)
{
    uc_gf_ctx rejected;

    if (check_field(4u, 0x13u) != 0 ||
        check_field(6u, 0x43u) != 0 ||
        check_field(8u, 0x11du) != 0 ||
        check_field(9u, 0x211u) != 0 ||
        check_field(13u, 0x201bu) != 0 ||
        check_field(14u, 0x4443u) != 0) {
        return 1;
    }

    if (uc_gf_init(&rejected, 15u, 0x8003u) == 0) {
        fputs("FAIL: GF(2^15) was unexpectedly accepted\n", stderr);
        return 1;
    }

    puts("PASS: GF(2^15) rejected (configured maximum is 14)");
    puts("PASS: all finite-field tests");
    return 0;
}
