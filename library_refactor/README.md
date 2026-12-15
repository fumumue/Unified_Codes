# Unified Codes: two-backend library layout (initial refactor)

This directory is a non-destructive refactoring copy of the two supplied C
sources. The original uploaded files are not modified.

## Layout

- `lib_unified.c`: implementation copied from `unified_codes(20261215-104336).c`
- `lib_hu.c`: implementation copied from `moffet_hu_complete_integrated(3).c`
- `common.h`: public declarations shared by the launcher and any future caller
- `main.c`: command-line dispatcher
- `Makefile`: builds two static libraries and links the launcher

The algorithms and their internal static functions are left in their original
translation units. The duplicated exported entry points are given distinct
linker names at compile time; no algorithm body has been merged.

## Build

```sh
make clean
make
```

Optional OpenMP build:

```sh
make clean
make OPENMP=-fopenmp
```

## Backend and family selection

`--engine` selects which source implementation is used:

```sh
./unified_codes --engine unified --family ag --help
./unified_codes --engine hu      --family ag --help
./unified_codes --engine unified --family classical --help
./unified_codes --engine hu      --family classical --help
```

`--engine unified` is the default. `--engine hu` selects the Hu-integrated
source. `--family ag|classical` selects the code-family parser within that
backend. Existing `--code` / `--mode` automatic selection of the classical
family is retained.

The two dimensions are intentionally separate:

- `--engine`: implementation revision / backend
- `--family`: AG or classical command family

`--help-all` prints help from both family parsers for the selected backend.

## Public function list (`common.h`)

Each backend exposes the same three entry points with separate names:

| Backend | AG command runner | Classical command runner | AG decode API |
|---|---|---|---|
| unified | `uc_ag_run` | `uc_classical_run` | `uc_ag_decode` |
| Hu | `hu_ag_run` | `hu_classical_run` | `hu_ag_decode` |

The decode API has the same signature in both backends. It accepts a received
symbol vector and caller-provided output buffers for error positions and
values. The internal helpers remain `static` and are deliberately not listed
in `common.h`; that keeps the shared header limited to the actual public API.

## Removing one backend later

The two static libraries are independent. If one backend is retired later,
remove its object/archive from the `unified_codes` link rule and remove the
corresponding declarations and dispatch branches from `common.h` / `main.c`.
The retained backend's source and internal algorithms do not need to be
rewritten for that cleanup.

## Current verification

Verified in this working directory:

- Both source copies compile as separate library objects.
- Both static archives are created and the combined executable links.
- The two backend symbol sets do not collide; exported names are namespaced.
- `--family ag --help` works for both backends.
- `--family classical --help` works for both backends.
- A small RM(1,3) classical-code smoke test runs successfully.

Compiler warnings remain (mostly unused static functions and ignored OpenMP
pragmas when OpenMP is not enabled). No algorithm-level equivalence or
cryptographic/security validation is claimed by this structural refactor.
