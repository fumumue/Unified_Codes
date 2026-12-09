# Unified Codes: embedded port scaffold

This directory is the **first portability step**, not a completed RTOS port.
The original root-level programs and the `main` branch are not changed by
this scaffold.

## Current state

- `port/uc_port.h`: small platform boundary for allocation, monotonic time,
  and logging.
- `core/uc_gf.h`, `core/uc_gf.c`: standalone table-based GF(2^m) module
  with caller-owned context and no heap allocation.
- `tests/gf_test.c`: exhaustive inverse checks and distributivity checks for
  GF(2^4), GF(2^6), GF(2^8), and GF(2^9).
- `port/uc_port_posix.c`: POSIX host implementation used for development.
- `tests/port_smoke.c`: smoke test for the boundary.
- `Makefile`: builds and runs that test without OpenMP.

The finite-field context uses fixed-size arrays. Its default context occupies
roughly 24 KiB, so embedded targets should define `UC_GF_MAX_M` to the smallest
field size they need (for example, `-DUC_GF_MAX_M=9`) and store the context in
static or otherwise deliberately managed memory, not on a small task stack.

The new finite-field module is separate, but the existing algorithm in
`../unified_codes.c` has **not yet been migrated to use it**. The original
source still owns its own global GF tables and routines. In particular, its direct use of
`malloc/free`, `clock_gettime`, standard I/O, process exit, and global
state still needs a controlled audit and refactor before it can be called
RTOS-ready.

## Host test

From the repository root:

```sh
make -C embedded clean check
```

Expected success lines include:

```
PASS: port allocation, release, clock and logging
PASS: GF(2^4), polynomial 0x13 (16 elements)
PASS: GF(2^6), polynomial 0x43 (64 elements)
PASS: GF(2^8), polynomial 0x11d (256 elements)
PASS: GF(2^9), polynomial 0x211 (512 elements)
PASS: all finite-field tests
```

## Planned porting sequence

1. Inventory OS/compiler dependencies in the existing C source.
2. Move the finite-field and decoder routines behind a stable core API.
3. Replace direct platform calls with the `uc_port_*` boundary where
   appropriate; keep algorithmic allocation limits explicit.
4. Replace the legacy GF globals/functions in `../unified_codes.c` with the
   new context API, preserving output and regression behavior.
5. Add a target-specific implementation of `uc_port.h` for the selected
   RTOS and toolchain.
6. Add target builds, stack/RAM measurements, and deterministic regression
   tests before claiming RTOS compatibility.

## RTOS adapter contract

An RTOS implementation should provide the same four functions. For example,
the allocator may use the RTOS heap only if that heap is enabled and sized
appropriately; the clock should convert the RTOS tick counter to milliseconds
without overflow; logging should route to the device's chosen diagnostic
channel.

No particular RTOS, MCU, driver, or communication protocol is assumed yet.
