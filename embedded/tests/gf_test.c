#include "uc_gf.h"

#include <stdio.h>

static int check_field(unsigned m, unsigned poly)
{
    uc_gf_ctx gf;
    uc_gf_elem a, b, c, d;
    unsigned x, y;

    if (uc_gf_init(&gf, m, poly) != 0) {
        fprintf(stderr, "GF(2^%u): initialization failed for poly 0x%x\n",
                m, poly);
        return 1;
    }

    /* Every nonzero element must have a multiplicative inverse. */
    for (x = 1; x < gf.size; ++x) {
        if (uc_gf_inv(&gf, (uc_gf_elem)x, &a) != 0 ||
            uc_gf_mul(&gf, (uc_gf_elem)x, a, &b) != 0 || b != 1u) {
            fprintf(stderr, "GF(2^%u): inverse test failed at %u\n", m, x);
            return 1;
        }
    }

    /* Check distributivity over the complete finite field. */
    for (x = 0; x < gf.size; ++x) {
        for (y = 0; y < gf.size; ++y) {
            if (uc_gf_mul(&gf, (uc_gf_elem)x, (uc_gf_elem)y, &a) != 0 ||
                uc_gf_mul(&gf, (uc_gf_elem)x,
                          uc_gf_add((uc_gf_elem)y, 1u), &b) != 0 ||
                uc_gf_mul(&gf, (uc_gf_elem)x, 1u, &c) != 0) {
                return 1;
            }
            d = uc_gf_add(a, c);
            if (b != d) {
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
    if (check_field(4u, 0x13u) != 0 ||
        check_field(6u, 0x43u) != 0 ||
        check_field(8u, 0x11du) != 0 ||
        check_field(9u, 0x211u) != 0) {
        return 1;
    }

    puts("PASS: all finite-field tests");
    return 0;
}
