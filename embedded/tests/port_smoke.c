#include "uc_port.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
    const char message[] = "platform abstraction smoke test";
    const uint64_t before = uc_port_monotonic_ms();
    char *buffer = (char *)uc_port_alloc(sizeof(message));

    if (buffer == NULL) {
        uc_port_log(UC_LOG_ERROR, "allocation failed");
        return 1;
    }

    memcpy(buffer, message, sizeof(message));

    if (uc_port_monotonic_ms() < before) {
        uc_port_log(UC_LOG_ERROR, "monotonic clock moved backwards");
        uc_port_free(buffer);
        return 1;
    }

    uc_port_log(UC_LOG_INFO, buffer);
    uc_port_free(buffer);

    puts("PASS: port allocation, release, clock and logging");
    return 0;
}
