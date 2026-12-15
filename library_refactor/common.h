#ifndef COMMON_H
#define COMMON_H

#include <stddef.h>
#include <stdint.h>

/* Backend A: unified_codes(20261215-104336).c */
int uc_ag_run(int argc, char **argv);
int uc_classical_run(int argc, char **argv);
int uc_ag_decode(int argc, char **argv, const uint16_t *received,
                 size_t received_len, size_t *error_positions,
                 uint16_t *error_values, size_t output_capacity,
                 size_t *error_count);

/* Backend B: moffet_hu_complete_integrated(3).c */
int hu_ag_run(int argc, char **argv);
int hu_classical_run(int argc, char **argv);
int hu_ag_decode(int argc, char **argv, const uint16_t *received,
                 size_t received_len, size_t *error_positions,
                 uint16_t *error_values, size_t output_capacity,
                 size_t *error_count);

#endif /* COMMON_H */
