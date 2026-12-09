# Unified Codes — X68000 / 68000 port

This is the embedded-port development area for the Unified_Codes project.
The initial target is the Sharp X68000 with a Motorola 68000 CPU and a GCC
toolchain. The code is being separated into a portable algebraic core and
platform-specific adapters.

## Build policy

- Plain hand-written GNU Makefile; no Autoconf or Automake.
- The standalone finite-field module uses conservative C syntax. The full unified decoder uses GNU C99 features.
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

The default `all` target builds only the C89 finite-field test. The POSIX
smoke test is optional:

```sh
make check-port
```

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

The POSIX adapter remains host-only. This change does not yet provide a
Human68k console adapter, device drivers, or an RTOS scheduler integration.

## Important scope boundary

This commit updates the standalone finite-field component only. The original
root-level `unified_codes.c` has not yet been refactored to call this API.
The AG-code decoders, large work arrays, POSIX timing, console I/O, and
process-exit paths remain to be audited and migrated. This is a first
compilable building block, not a completed X68000 decoder or RTOS port.

## Next steps

1. Build and run the GF test with host GCC.
2. Build the same test with the installed X68000 GCC.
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
3. The source contains OpenMP pragmas. The X68000 target does not enable OpenMP; GCC should ignore those pragmas with the configured warning suppression, and the parallel sections will not execute in parallel.
4. Console output still uses the standard C I/O library. Human68k-specific console behavior and any RTOS task/interrupt integration remain separate tasks.
5. No X68000 compiler build, link, emulator run, or hardware run has yet been independently verified.

Do not treat this branch as an X68000-ready release until those checks pass.
