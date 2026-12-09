#include "uc_task.h"

int uc_task_entry(const uc_task_ops *ops, void *argument)
{
    int result;

    if (ops == 0 || ops->init == 0 || ops->step == 0) {
        return -1;
    }

    result = ops->init(argument);
    if (result != 0) {
        return result;
    }

    for (;;) {
        result = ops->step(argument);
        if (result != 0) {
            break;
        }
        if (ops->wait != 0) {
            ops->wait(argument);
        }
    }

    if (ops->shutdown != 0) {
        ops->shutdown(argument);
    }

    return (result > 0) ? 0 : result;
}
