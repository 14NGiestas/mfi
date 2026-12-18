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

**Status:** Open, not fully diagnosed (gfortran 15.3.0 / fpm 0.13).

**Symptom:** after registering a new routine in one of the `COLLECT` lists and running
`make clean && make`, a newly written wrapper calling the new `f77_<name>` generic (or its
specific) fails with `-Werror=implicit-interface`, "is not PURE", or
"Type mismatch between actual argument at (1) and actual argument at (2)", while a
standalone probe program compiled against the same `.mod` files resolves the same generic
without any error.

**Observed with (abandoned for now):** `?spgvx`/`?hpgvx`, `?stevr`, `?lanst`/`?lanht`.

**Not the cause (all ruled out by probes):** wrong dummy types, missing `intent`, fypp
delimiter slips, aliasing of `intent(out)` dummies, missing `@:defaults`, stale working
directories, compile flags, `mfi_lapack_util`, two call sites per module.

**Workarounds that have helped in other cases:** delete the build directory
(`rm -rf build`) and rebuild; run the build twice; import the specific through an
`only:` clause (works in probes); avoid grouping the real and complex variants of a
routine behind one generic when only their *kinds* differ.

**Lesson:** when a new wrapper hits this, first check the wrapper against the LAPACK
reference ABI and run the targeted test once with `rm -rf build`; if it persists, park the
routine and move on rather than bisecting the compiler.
