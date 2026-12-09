#ifndef UC_PORT_H
#define UC_PORT_H

/*
 * Platform boundary for Unified Codes.
 *
 * The algorithm layer must call these functions instead of depending directly
 * on POSIX, a particular RTOS, or a board support package.
 */
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    UC_LOG_ERROR = 0,
    UC_LOG_WARN  = 1,
    UC_LOG_INFO  = 2,
    UC_LOG_DEBUG = 3
} uc_log_level;

/* Allocate/release memory. A zero-byte allocation may return NULL. */
void *uc_port_alloc(size_t size);
void uc_port_free(void *ptr);

/* Monotonic milliseconds; must not move backwards during a running system. */
uint64_t uc_port_monotonic_ms(void);

/* Platform logging. The message is a NUL-terminated string. */
void uc_port_log(uc_log_level level, const char *message);

#ifdef __cplusplus
}
#endif

#endif /* UC_PORT_H */
