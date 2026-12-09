#ifndef UC_TASK_H
#define UC_TASK_H

/*
 * OS-neutral task lifecycle.
 *
 * This module does NOT create an RTOS task. The selected ITRON/RTOS adapter
 * calls uc_task_entry() from its native task entry function.
 */
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    /* Return 0 on success; nonzero aborts before step(). */
    int (*init)(void *argument);
    /*
     * Called repeatedly by uc_task_entry().
     * Return 0 to continue, a positive value for normal completion,
     * or a negative value for an application error.
     */
    int (*step)(void *argument);
    /*
     * Optional idle/wait hook called after step() returns 0.
     * In an RTOS adapter, block or yield here (e.g. wait for an event).
     * Leaving it NULL creates a tight loop and is unsuitable for shared CPUs.
     */
    void (*wait)(void *argument);
    /* Called once after successful init, including after step() failure. */
    void (*shutdown)(void *argument);
} uc_task_ops;

/* Runs one application task lifecycle in the calling RTOS task context. */
int uc_task_entry(const uc_task_ops *ops, void *argument);

#ifdef __cplusplus
}
#endif

#endif /* UC_TASK_H */
