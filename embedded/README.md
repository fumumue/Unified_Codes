# Unified Codes — X68000 / 68000 port

This is the embedded-port development area for the Unified_Codes project.
The initial target is the Sharp X68000 with a Motorola 68000 CPU and a GCC
toolchain. The code is being separated into a portable algebraic core and
platform-specific adapters.

## Recommended target environment and toolchain

- **CPU:** Motorola 68000, or a strictly compatible 68000/68010-class target.
  The X68000's native 68000 instruction set is the baseline.
- **Compiler:** a cross-GCC toolchain targeting the actual X68000 runtime ABI,
  such as `m68k-unknown-elf-gcc` or the compiler provided by the X68000
  toolchain you selected. Prefer the name and sysroot supplied by that
  toolchain; the Makefile's `CC=...` override is not a universal compiler name.
- **Suggested baseline flags:** `-m68000 -O2 -std=gnu99 -Wall -Wextra
  -DUC_X68000`. Do not enable 68020/68030/68040 instructions unless the
  hardware target is known to support them.
- **Runtime:** confirm the C library, startup code, linker script, and
  exception-vector setup before building. An RTOS adapter should provide
  allocation, monotonic time, and logging through `embedded/port/uc_port.h`.
- **Memory model:** leave enough stack for the task because large contexts and
  tables must not be placed on a small task stack. Use static storage or a
  dedicated memory region. A smaller `UC_GF_MAX_M` configuration is recommended
  for memory-constrained targets.
- **Integer and alignment:** verify target `int`, `long`, `size_t`, alignment,
  endianness, and 64-bit support. The current source is conservative but has
  not yet been ABI-verified on every 68000 toolchain.
- **Floating point:** most arithmetic is integer-based, but the full application
  includes `double`; the target libc/FPU software-float configuration must be
  checked and can substantially affect code size and timing.
- **RTOS:** use one RTOS consistently. The project is not automatically
  thread-safe and uses dynamic allocation and global/static state. Do not
  enable host OpenMP on 68000 builds; configure task ownership, mutexes, and
  stack sizes explicitly.
- **Verification:** host and target builds are not sufficient proof of hardware
  compatibility. Perform at least a GF smoke test, an object/build-size check,
  an emulator run if available, and a real X68000 run.

The exact compiler executable, linker options, startup code, C runtime, and RTOS
API vary by distribution and board. This branch does not yet claim a particular
cross-toolchain or RTOS as officially supported.

## Build policy

- Plain hand-written GNU Makefile; no Autoconf or Automake.
- The finite-field module and its test are currently built with GNU C99 flags in the supplied Makefile. The full unified decoder also uses GNU C99 features; this is not a C89-only project.
- Use the X68000 GCC executable by overriding `CC` on the make command line.
- The POSIX adapter is only a host-development aid; it is not the X68000 port.
- No claim of X68000 hardware testing is made until an actual target build and
  run have been performed.

## Current finite-field module

`core/uc_gf.c` and `core/uc_gf.h` implement table-based GF(2^m) arithmetic.
The default compile-time maximum is `UC_GF_MAX_M=14`.

Supported field degrees are:

- `1 <= m <= 14`: accepted, provided the supplied polynomial is primitive.
- `m = 15` or larger: rejected at initialization (and values above the
  configured compile-time maximum are rejected by the header).

Verified primitive-polynomial test cases:

| Field | Polynomial | Hex |
|---|---|---:|
| GF(2^4) | x^4 + x + 1 | 0x13 |
| GF(2^6) | x^6 + x + 1 | 0x43 |
| GF(2^8) | x^8 + x^4 + x^3 + x^2 + 1 | 0x11d |
| GF(2^9) | x^9 + x^4 + 1 | 0x211 |
| GF(2^13) | x^13 + x^4 + x^3 + x + 1 | 0x201b |
| GF(2^14) | x^14 + x^10 + x^6 + x + 1 | 0x4443 |

The test checks every nonzero element's inverse and uses deterministic
commutativity/distributivity samples. Pairwise exhaustive testing at m=14
would require more than 268 million pairs, so it is intentionally not used
for the default target test.

## Memory note

At the default maximum m=14, one `uc_gf_ctx` is approximately 96 KiB
(the exact size depends on the compiler's structure alignment). Do not put
this object on a small task stack. Prefer static storage or a dedicated
memory region. A smaller build can reduce the table footprint, for example:

```sh
make clean check-gf CPPFLAGS="-Icore -Iport -DUC_GF_MAX_M=9"
```

The field-degree limit is a maximum, not a requirement: a build configured
with a smaller `UC_GF_MAX_M` cannot initialize larger fields.

## Host build and test

With a normal host GCC:

```sh
make clean check
```

The default `all` target builds the finite-field test executable. To run both
host-side tests (finite-field arithmetic and the POSIX adapter) in one step:

```sh
make clean check-all
```

The individual test targets remain available:

```sh
make check-gf
make check-port
```

`check-all` is a host-side test target; it does not compile or execute the
X68000 application. The GitHub Actions workflow
[`.github/workflows/x68000-host-check.yml`](../.github/workflows/x68000-host-check.yml)
runs `check-all` and then builds the main decoder with host GCC. It does not
perform a 68000 cross-build.

## X68000 toolchain

The exact GCC command name and runtime/linker options depend on the installed
X68000 GCC distribution. The full application uses GNU C99 features (for
example, declarations in for-loop initializers); it is not a C89 program.

Compile the full source to an object first:

```sh
make clean x68000-obj CC=YOUR_X68000_GCC
```

Attempt a complete link with:

```sh
make x68000 CC=YOUR_X68000_GCC
```

The X68000 profile currently sets MAXB=4096, MAXT=256, and MAXGENUS=4096
to avoid the very large desktop defaults. These are provisional compile-time
capacity limits, not a guarantee that the resulting program fits a particular
X68000 memory configuration. The actual RAM map, linker script, C library,
stack size, and available memory must be checked before running it.

With UC_X68000 defined, the source uses ISO C clock() for timing instead of
POSIX clock_gettime(), and supplies local ISO C implementations for the
strdup() and strtok_r() functions used by its command-line parser. The clock()
result measures processor time rather than monotonic wall-clock time.

The FR SIMD implementation is compiled only on x86-64 GCC/Clang builds. Other
architectures, including Motorola 68000, use the scalar finite-field update
path; no x86 intrinsic is required by the 68000 build.

The POSIX adapter remains host-only. This change does not yet provide a
Human68k console adapter, device drivers, or an RTOS scheduler integration.

## Important scope boundary

This commit updates the standalone finite-field component only. The original
root-level `unified_codes.c` has not yet been refactored to call this API.
The AG-code decoders, large work arrays, POSIX timing, console I/O, and
process-exit paths remain to be audited and migrated. This is a first
compilable building block, not a completed X68000 decoder or RTOS port.

## Next steps

1. Run `make clean check-all` with host GCC to test the GF module and POSIX adapter.
2. Build the GF test with the installed X68000 GCC.
3. Record target ABI, integer sizes, memory map, and runtime constraints.
4. Add a platform adapter for the selected X68000 environment/RTOS.
5. Migrate the original decoder's GF operations to this context API.
6. Add bounded-memory decoder tests and measure execution time on target.


## Main decoder migration status

The embedded branch now contains a first X68000-oriented build path for the actual top-level `unified_codes.c`, not just the standalone field test.

Changes made to the main source on this branch:

- Added `UC_X68000` timing fallback using ISO C `clock()`.
- Added local ISO C `strdup()` and `strtok_r()` compatibility helpers for the command-line parser when building with `UC_X68000`.
- Raised the classical-code engine's `MAXM` limit from 12 to 14.
- Made `MAXB`, `MAXT`, and `MAXGENUS` overridable at compile time.
- Added host and X68000 build targets to the hand-written Makefile.

Important remaining work:

1. The legacy decoder still has two separate global finite-field table implementations; they have not yet been replaced by the new `uc_gf_ctx` API.
2. The decoder still uses dynamic allocation extensively. The X68000 build profile only reduces several large compile-time arrays; it does not yet provide a fully static-memory execution mode.
3. The source contains OpenMP pragmas. The X68000 target does not enable OpenMP; GCC should ignore those pragmas with the configured warning suppression, and the parallel sections will not execute.
4. Console output still uses the standard C I/O library. Human68k-specific console behavior and any RTOS task/interrupt integration remain separate tasks.
5. No X68000 compiler build, link, emulator run, or hardware run has yet been independently verified.

Do not treat this branch as an X68000-ready release until those checks pass.
