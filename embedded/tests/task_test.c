#include "uc_task.h"

#include <stdio.h>

typedef struct {
    int steps;
    int shutdown_called;
} test_state;

static int test_init(void *argument)
{
    test_state *state = (test_state *)argument;
    state->steps = 0;
    state->shutdown_called = 0;
    return 0;
}

static int test_step(void *argument)
{
    test_state *state = (test_state *)argument;
    ++state->steps;
    return (state->steps == 3) ? 1 : 0;
}

static void test_wait(void *argument)
{
    (void)argument;
}

static void test_shutdown(void *argument)
{
    test_state *state = (test_state *)argument;
    state->shutdown_called = 1;
}

int main(void)
{
    const uc_task_ops ops = {
        test_init, test_step, test_wait, test_shutdown
    };
    test_state state;
    int result = uc_task_entry(&ops, &state);

    if (result != 0 || state.steps != 3 || !state.shutdown_called) {
        puts("FAIL: task lifecycle");
        return 1;
    }

    puts("PASS: task lifecycle");
    return 0;
}
