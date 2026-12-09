#define _POSIX_C_SOURCE 200809L

#include "uc_port.h"

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

void *uc_port_alloc(size_t size)
{
    if (size == 0) {
        return NULL;
    }
    return malloc(size);
}

void uc_port_free(void *ptr)
{
    free(ptr);
}

uint64_t uc_port_monotonic_ms(void)
{
    struct timespec ts;

    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) {
        return 0;
    }

    return (uint64_t)ts.tv_sec * UINT64_C(1000)
         + (uint64_t)ts.tv_nsec / UINT64_C(1000000);
}

void uc_port_log(uc_log_level level, const char *message)
{
    static const char *const names[] = {
        "ERROR", "WARN", "INFO", "DEBUG"
    };
    const char *name = "UNKNOWN";

    if (level >= UC_LOG_ERROR && level <= UC_LOG_DEBUG) {
        name = names[(unsigned)level];
    }

    if (message != NULL) {
        (void)fprintf(stderr, "[%s] %s\n", name, message);
    }
}
