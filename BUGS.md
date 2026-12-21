# Known Issues

## gfortran -O2 optimizer bug with external LAPACK wrappers ~~(fixed in gfortran 15)~~

**Status:** Fixed in gfortran 15.2.0. No longer affects CI.

**Historical record:** With gfortran 13/14 and `-O2`, `abs(A_in - A_rf)` returned stale values
(the original matrix A) instead of zeros after LAPACK factorization. The optimizer at `-O2`
failed to reload array values from memory after external subroutine calls, reusing stale
register contents instead.

**Workaround (for older gfortran):** Use `--profile debug` (or `-O0`) for testing in CI.

**Affected:** gfortran 13/14 with `-O2` optimization. Not reproducible on gfortran 15.2.0.

## New f77 generic not visible to a fresh wrapper after incremental builds

**Status:** Resolved (root cause: stray `.mod` files in the repository root).

**Symptom:** after registering a new routine in one of the `COLLECT` lists and
running `make clean && make`, a newly written wrapper calling the new
`f77_<name>` generic (or its specific) failed with
`-Werror=implicit-interface`, "is not PURE", or
"Type mismatch between actual argument at (1) and actual argument at (2)",
while a standalone probe program compiled against the same build `.mod`
files resolved the same generic without any error.

**Root cause:** manual `gfortran -c ...` invocations without `-J` (for example
from debugging sessions or reviewer subagents) leave `.mod` files in the
repository root. They are gitignored, so they accumulate silently, and
gfortran searches the current directory before the `-I` directories - so
builds from the repo root picked up stale interfaces instead of the freshly
built ones.

**Fix:** delete stray `*.mod` files from the repository root before
rebuilding, and always pass `-J <dir>` to manual gfortran invocations.
After cleaning them, `?lanst`/`?lanht` compile and pass all four precisions.

## Abort in the threaded BLAS when OpenMP is enabled

**Status:** Environment-specific (OpenMP-enabled Reference BLAS), not an
MFI defect.

**Symptom:** a test exercising `?tgsna` with `JOB='V'`/`'B'` aborted with
`munmap_chunk(): invalid pointer` inside `gomp_team_end`, called from
`exec_blas`/`blas_level1_thread` (from `slaswp_` in `slatdf_`, itself called
by `stgsy2_`/`stgsyl_`/`stgsna_`).

**Analysis:** the same call sequence runs fine in executables that do not
link libgomp and under AddressSanitizer, so the abort comes from the
OpenMP-enabled Reference BLAS creating a team for a level-1 operation on
a tiny matrix and corrupting the heap when the team ends. The MFI wrapper
arguments were validated against Reference LAPACK.

**Workaround:** in this environment, avoid testing routines that drive
`?tgsyl` (for example `?tgsna` with `JOB='V'` or `'B'`).
