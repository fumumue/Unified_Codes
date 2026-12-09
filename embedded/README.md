# Unified Codes — X68000 / 68000 port

This is the embedded-port development area for the Unified_Codes project.
The initial target is the Sharp X68000 with a Motorola 68000 CPU and a GCC
toolchain. The code is being separated into a portable algebraic core and
platform-specific adapters.

## Build policy

- Plain hand-written GNU Makefile; no Autoconf or Automake.
- The finite-field core is written to the C89 language subset.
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
X68000 GCC distribution. Once that executable is identified, use:

```sh
make clean check-gf CC=YOUR_X68000_GCC
```

This compiles the finite-field module and test with the selected compiler.
Running the resulting executable still requires the matching X68000 runtime
or emulator environment.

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
