# LAPACK Coverage Roadmap

Roadmap for MFI's LAPACK coverage, generated on 2026-12-09 by comparing the
Reference-LAPACK `SRC` file listing (994 source files) against the coverage
tables in `docs/COVERAGE.md`. Base routine names are the file stems with the
`.f`/`.f90` extension and one leading `s`/`d`/`c`/`z` type prefix removed
(e.g. `sgeqrf` → `geqrf`, `dlamch` → `lamch`), deduplicated. A routine counts
as covered when `docs/COVERAGE.md` lists it with `:+1:`, `f77`, or `mfi_<name>`.
Regenerate the source listing with:

```sh
gh api repos/Reference-LAPACK/lapack/contents/SRC --paginate --jq '.[].name' | grep -E '\.(f|f90)$'
```

**Summary:** 697 LAPACK base routines · 129 covered by MFI · 568 missing · 229 of the missing are auxiliary helpers.

(`docs/COVERAGE.md` also covers `?lamch`, which lives in `INSTALL` rather than `SRC` and is therefore not part of the 697.)

## Missing driver routines

| Family | Missing routines |
|--------|------------------|
| General eigen (nonsymmetric) | ?gees, ?geevx, ?gges, ?ggevx |
| SVD | ?gejsv, ?bdsqr, ?bdsdc |
| Simple linear solvers | ?gbsvx, ?gesvx, ?gtsvx, ?ptsvx, ?hesvx, ?hpsvx, ?sysvx, ?posvx, ?pbsvx, ?ppsvx, ?spsvx, ?sposv, ?sgesv |
| Symmetric/Hermitian eigen | ?syevd, ?syevr, ?syevx, ?hbevd, ?hbevx, ?sbevd, ?sbevx, ?hpevd, ?hpevx, ?spevd, ?spevx, ?stevr, ?stevx |
| Generalized symmetric/Hermitian eigen | ?hegvx, ?hbgv, ?hbgvd, ?hbgvx, ?hpgv, ?hpgvd, ?hpgvx, ?sygvd, ?sygvx, ?sbgv, ?sbgvd, ?sbgvx, ?spgv, ?spgvd, ?spgvx |
| CS decomposition | ?bbcsd, ?orcsd, ?uncsd |

`?hegv` is already covered and is not listed. `?sposv` and `?sgesv` are the
mixed-precision iterative-refinement drivers.

Variant-specific routines (`?*_2stage`, `?*_aa`, `?*_rk`, `?*_rook`, `?*xx`)
are excluded from this list. The suffix-based classification also flags
`?b2st_kernels`, which are 2-stage tridiagonal reduction kernels rather than
drivers.

## Notable other computational routines

| Family | Missing routines |
|--------|------------------|
| Tall-skinny QR (TSQR) | ?gelq, ?gelqt, ?gemqr, ?gemqrt, ?geqr, ?geqrt, ?getsqrhrt, ?orgtsqr, ?ungtsqr |
| Pivoted QR | ?geqp3rk |
| Hessenberg/Schur | ?hseqr, ?hsein, ?hgeqz |
| Eigenvectors / invariant subspaces | ?trevc, ?trsna, ?trsen, ?trsyl, ?tgevc, ?tgsen, ?tgsyl |
| RZ factorization | ?ormrz, ?unmrz |
| Cholesky with pivoting | ?pstf2 |
| SVD extras | ?gesvj, ?gesvdq, ?gesvdx, ?bdsvdx |
| Generalized eigen reduction | ?hegst, ?hbgst, ?hpgst, ?sygst, ?sbgst, ?spgst |

## Missing auxiliary routines

**234** base names are auxiliary: the `?la*`/`?ila*` internal helpers
(work-array manipulation, norms, Givens rotations, Householder
generation/application, deflation) plus `DISNA`/`DISNAN`. These are
implementation details; the handful exposed so far (`?lartg`, `?larfg`, `?larf`, `?lacpy`, `?laswp`) are wrapped as needed.

## Recently completed

- Least squares: `?gels` (modern wrapper), `?gelst`, `?getsls`, `?gelss`,
  `?gelsy` (F77 interfaces).
- `?gelsd`: pending because of an unreliable LAPACK workspace query; only the
  F77 interface is listed in `docs/COVERAGE.md`.
- Constrained least squares / linear model: `?gglse`, `?ggglm` (F77 interfaces).
- `?lartg` plane-rotation generation, exposed as `mfi_lartg`.
- `?larfg` Householder reflector generation, exposed as `mfi_larfg`.
- `?larf` Householder reflector application, exposed as `mfi_larf`.
- `?lacpy` matrix copy, exposed as `mfi_lacpy`.
- `?gesdd` divide-and-conquer SVD.
- `?geev` general eigenproblem driver.
- `?ggev` generalized eigenproblem driver.
- `?geqp3` QR with column pivoting.
- `?pstrf` pivoted Cholesky.
- `?trtri` triangular inverse.
- `?gecon` condition number estimate.
- `?trcon` triangular condition number estimate.
- `?gelqf` LQ factorization.
- `?sytrd`/`?hetrd` tridiagonal reduction.
- `?geqlf` QL factorization.
- `?orglq`, `?orgql`, `?unglq`, `?ungql` Q generation from LQ/QL.
- `?getf2`, `?potf2`, `?trti2` unblocked factorizations / triangular inverse.
- `?gbtrf` banded LU factorization.
- `?gbtf2` unblocked banded LU factorization.
- `?potrf2` recursive Cholesky factorization.
- `?geqrfp` QR with non-negative diagonal.
- `?pttrf` tridiagonal Cholesky factorization.
- `?pttrs` tridiagonal Cholesky solve.
- `?gttrf` tridiagonal LU factorization.
- `?gttrs` tridiagonal LU solve.
- `?pbtrf` banded Cholesky factorization.
- `?pbtrs` banded Cholesky solve.
- `?pbcon` banded Cholesky condition estimate.
- `?gbtrf` banded LU factorization.
- `?gbtrs` banded LU solve.
- `?gbsv` banded linear solve driver.
- `?pbsv` banded SPD solve driver.
- `?ppsv` packed SPD solve driver.
- `?pptri` packed Cholesky inverse.
- `?pptrs` packed Cholesky solve.
- `?sptrf` packed symmetric indefinite factorization.
- `?sptrs` packed symmetric solve.
- `?spsv` packed symmetric solve driver.
- `?hpsv` packed Hermitian solve driver.
- `?sycon`/`?hecon` condition estimators.
