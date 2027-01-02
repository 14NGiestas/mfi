# Supported Routines

Complete BLAS and LAPACK coverage matrix. `:+1:` means a modern MFI wrapper
exists; `f77` means only the F77 interface is provided. See
[ROADMAP.md](ROADMAP.md) for what is still missing.

## BLAS

### Level 1

<details>
<summary>Click to expand</summary>

| Status | Name   | Description |
|--------|--------|-------------|
| :+1: | asum   | Sum of vector magnitudes |
| :+1: | axpy   | Scalar-vector product |
| :+1: | copy   | Copy vector |
| :+1: | dot    | Dot product |
| :+1: | dotc   | Dot product conjugated |
| :+1: | dotu   | Dot product unconjugated |
| f77 | sdsdot | Extended precision inner product |
| f77 | dsdot  | Extended precision inner product with double result |
| :+1: | nrm2   | Vector 2-norm (Euclidean norm) |
| :+1: | rot    | Plane rotation |
| :+1: | rotg   | Generate Givens rotation |
| :+1: | rotm   | Modified Givens rotation |
| :+1: | rotmg  | Generate modified Givens rotation |
| :+1: | scal   | Vector-scalar product |
| :+1: | swap   | Vector-vector swap |

</details>

### Level 1 — Extensions

<details>
<summary>Click to expand</summary>

| Status | Name  | Description |
|--------|-------|-------------|
| :+1: | iamax | Index of maximum absolute value element |
| :+1: | iamin | Index of minimum absolute value element |
| :+1: | lamch | Machine precision parameters |

</details>

### Level 2

<details>
<summary>Click to expand</summary>

| Status | Name | Description |
|--------|------|-------------|
| :+1: | gbmv | Matrix-vector product (general band) |
| :+1: | gemv | Matrix-vector product (general) |
| :+1: | ger  | Rank-1 update (general) |
| :+1: | gerc | Rank-1 update (general, conjugated) |
| :+1: | geru | Rank-1 update (general, unconjugated) |
| :+1: | hbmv | Matrix-vector product (Hermitian band) |
| :+1: | hemv | Matrix-vector product (Hermitian) |
| :+1: | her  | Rank-1 update (Hermitian) |
| :+1: | her2 | Rank-2 update (Hermitian) |
| :+1: | hpmv | Matrix-vector product (Hermitian packed) |
| :+1: | hpr  | Rank-1 update (Hermitian packed) |
| :+1: | hpr2 | Rank-2 update (Hermitian packed) |
| :+1: | sbmv | Matrix-vector product (symmetric band) |
| :+1: | spmv | Matrix-vector product (symmetric packed) |
| :+1: | spr  | Rank-1 update (symmetric packed) |
| :+1: | spr2 | Rank-2 update (symmetric packed) |
| :+1: | symv | Matrix-vector product (symmetric) |
| :+1: | syr  | Rank-1 update (symmetric) |
| :+1: | syr2 | Rank-2 update (symmetric) |
| :+1: | tbmv | Matrix-vector product (triangular band) |
| :+1: | tbsv | Solve (triangular band) |
| :+1: | tpmv | Matrix-vector product (triangular packed) |
| :+1: | tpsv | Solve (triangular packed) |
| :+1: | trmv | Matrix-vector product (triangular) |
| :+1: | trsv | Solve (triangular) |

</details>

### Level 3

<details>
<summary>Click to expand</summary>

| Status | GPU | Name  | Description |
|--------|-----|-------|-------------|
| :+1: | :white_check_mark: | gemm  | General matrix-matrix product |
| :+1: | :white_check_mark: | hemm  | Hermitian × general matrix product |
| :+1: | | herk  | Hermitian rank-k update |
| :+1: | | her2k | Hermitian rank-2k update |
| :+1: | :white_check_mark: | symm  | Symmetric × general matrix product |
| :+1: | | syrk  | Symmetric rank-k update |
| :+1: | | syr2k | Symmetric rank-2k update |
| :+1: | :white_check_mark: | trmm  | Triangular × general matrix product |
| :+1: | :white_check_mark: | trsm  | Solve with triangular matrix |

</details>

## LAPACK

LAPACK coverage is growing — routines are implemented as needed.

### Factorization and Solve

<details>
<summary>Click to expand</summary>

| Status | Name  | Description |
|--------|-------|-------------|
| :+1: | gecon | Condition number estimate (general) |
| :+1: | geequ | Equilibration (general matrix) |
| :+1: | gbequ | Equilibration (band matrix) |
| :+1: | poequ | Equilibration (positive definite matrix) |
| :+1: | ppequ | Equilibration (positive definite, packed) |
| :+1: | pbequ | Equilibration (positive definite, band) |
| :+1: | gbequb | Equilibration (band matrix, radix powers) |
| :+1: | geequb | Equilibration by powers of the radix |
| :+1: | laqge | Scale/equilibrate general matrix (from geequ factors) |
| :+1: | gelqf | LQ factorization |
| :+1: | geqlf | QL factorization |
| :+1: | geqp3 | QR factorization with column pivoting |
| :+1: | geqr2 | QR factorization (unblocked) |
| :+1: | gelq2 | LQ factorization (unblocked) |
| :+1: | geql2 | QL factorization (unblocked) |
| :+1: | gerq2 | RQ factorization (unblocked) |
| :+1: | geqrf | QR factorization |
| :+1: | geqrfp | QR factorization (non-negative diagonal) |
| :+1: | gerqf | RQ factorization |
| :+1: | tzrzf | RZ factorization |
| :+1: | gbsv  | Solve banded system (LU) |
| :+1: | gbsvx | Expert solve banded linear system (equilibration, condition + error bounds) |
| :+1: | gerfs | Refine solution and error bounds (general) |
| :+1: | gbrfs | Refine solution and error bounds (banded) |
| :+1: | gbcon | Condition number estimate (banded) |
| :+1: | gbtrf | LU factorization (banded) |
| :+1: | gbtf2 | LU factorization (banded, unblocked) |
| :+1: | gbtrs | Solve with banded LU factors |
| :+1: | gbbrd | Reduce band matrix to bidiagonal form |
| :+1: | getf2 | LU factorization (unblocked) |
| :+1: | getrf | LU factorization |
| :+1: | getri | Matrix inverse (from LU) |
| :+1: | getrs | Solve with LU-factored matrix |
| :+1: | getc2 | LU factorization with complete pivoting |
| :+1: | gesc2 | Solve with complete-pivoting LU factors |
| :+1: | gesv  | Solve linear system (LU + solve) |
| :+1: | gesvx | Expert solve linear system (equilibration, condition + error bounds) |
| :+1: | gtsv  | Solve tridiagonal system |
| :+1: | gtsvx | Expert solve general tridiagonal system (condition + error bounds) |
| :+1: | gttrf | LU factorization (tridiagonal) |
| :+1: | gttrs | Solve with tridiagonal LU factors |
| :+1: | gtts2 | Solve tridiagonal system (from LU factor) |
| :+1: | lagtm | Tridiagonal matrix-matrix product |
| :+1: | las2  | Singular values of 2x2 triangular |
| :+1: | lasv2 | SVD of 2x2 triangular |
| :+1: | lanv2 | Schur factorization of 2x2 real matrix |
| :+1: | lasr  | Apply plane rotations |
| :+1: | lasrt | Sort vector |
| :+1: | lassq | Scaled sum of squares update |
| :+1: | disna | Eigenvector/singular vector condition numbers |
| :+1: | laruv | Uniform(0,1) random vector |
| :+1: | larnv | Random vector (uniform/normal) |
| :+1: | lauu2 | Triangular factor product (unblocked) |
| :+1: | lauum | Triangular factor product |
| :+1: | hetrf | Bunch-Kaufman factorization (Hermitian) |
| :+1: | hetf2 | Bunch-Kaufman factorization (Hermitian, unblocked) |
| :+1: | hecon | Condition number estimate (Hermitian) |
| :+1: | hesv  | Solve linear system (Hermitian indefinite) |
| :+1: | pbsv  | Solve banded system (Cholesky) |
| :+1: | pbstf | Split Cholesky factorization (banded) |
| :+1: | pbsvx | Expert solve linear system (banded Cholesky, equilibration, condition + error bounds) |
| :+1: | pbcon | Condition number estimate (banded Cholesky) |
| :+1: | pbtf2 | Cholesky factorization (banded, unblocked) |
| :+1: | pbtrf | Cholesky factorization (banded) |
| :+1: | pbtrs | Solve with banded Cholesky factors |
| :+1: | pbrfs | Refinement of solution (banded SPD) |
| :+1: | pocon | Condition number estimate (Cholesky) |
| :+1: | ppcon | Condition number estimate (packed Cholesky) |
| :+1: | posv  | Solve linear system (Cholesky) |
| :+1: | posvx | Expert solve linear system (Cholesky, equilibration, condition + error bounds) |
| :+1: | ppsv  | Solve linear system (packed Cholesky) |
| :+1: | ppsvx | Expert solve linear system (packed Cholesky, equilibration, condition + error bounds) |
| :+1: | pptri | Inverse (packed Cholesky) |
| :+1: | sptri | Inverse of a packed symmetric indefinite matrix |
| :+1: | hptri | Inverse of a packed Hermitian indefinite matrix |
| :+1: | pptrf | Cholesky factorization (packed) |
| :+1: | pptrs | Solve with packed Cholesky factors |
| :+1: | pprfs | Refinement of solution (packed SPD) |
| :+1: | sprfs | Refinement of solution (packed symmetric) |
| :+1: | hprfs | Refinement of solution (packed Hermitian) |
| :+1: | spsv  | Solve linear system (packed symmetric indefinite) |
| :+1: | spsvx | Expert solve linear system (packed symmetric indefinite, condition + error bounds) |
| :+1: | hpsvx | Expert solve linear system (packed Hermitian indefinite, condition + error bounds) |
| :+1: | spcon | Condition number estimate (packed symmetric) |
| :+1: | sptrf | Bunch-Kaufman factorization (packed symmetric) |
| :+1: | sptrs | Solve with packed symmetric factors |
| :+1: | hptrs | Solve with packed Hermitian indefinite factors |
| :+1: | hpsv  | Solve linear system (packed Hermitian indefinite) |
| :+1: | hptrf | Bunch-Kaufman factorization (packed Hermitian) |
| :+1: | potf2 | Cholesky factorization (unblocked) |
| :+1: | potrf | Cholesky factorization |
| :+1: | potrf2 | Cholesky factorization (recursive) |
| :+1: | potri | Matrix inverse (from Cholesky) |
| :+1: | potrs | Solve with Cholesky-factored matrix |
| :+1: | porfs | Refine solution and error bounds (positive definite) |
| :+1: | pstrf | Cholesky factorization with pivoting |
| :+1: | pstf2 | Cholesky factorization with pivoting (unblocked) |
| :+1: | ptsv  | Solve tridiagonal system (positive definite) |
| :+1: | ptsvx | Expert solve tridiagonal positive definite system (condition + error bounds) |
| :+1: | pttrf | Cholesky factorization (tridiagonal) |
| :+1: | ptcon | Condition number estimate (tridiagonal SPD) |
| :+1: | gtcon | Condition number estimate (tridiagonal) |
| :+1: | pftrf | Cholesky factorization (RFP) |
| :+1: | pftrs | Solve with RFP Cholesky factors |
| :+1: | pftri | Inverse (RFP Cholesky) |
| :+1: | pttrs | Solve with tridiagonal Cholesky-factored matrix |
| :+1: | ptrfs | Refine solution and error bounds (tridiagonal positive definite) |
| :+1: | hetrd | Tridiagonal reduction (Hermitian) |
| :+1: | sytrd | Tridiagonal reduction (symmetric) |
| :+1: | sytrf | Bunch-Kaufman factorization (symmetric) |
| :+1: | sytf2 | Bunch-Kaufman factorization (symmetric, unblocked) |
| :+1: | sytri | Inverse from Bunch-Kaufman factors (symmetric) |
| :+1: | hetri | Inverse from Bunch-Kaufman factors (Hermitian) |
| :+1: | sycon | Condition number estimate (symmetric) |
| :+1: | sysv  | Solve linear system (symmetric indefinite) |
| :+1: | sysvx | Expert solve linear system (symmetric indefinite, condition + error bounds) |
| :+1: | hesvx | Expert solve linear system (Hermitian indefinite, condition + error bounds) |
| :+1: | trsyl | Sylvester equation (triangular) |
| :+1: | tgsyl | Generalized Sylvester equation |
| :+1: | trevc | Eigenvectors of a triangular matrix |
| :+1: | trexc | Reorder Schur form |
| :+1: | tgexc | Reorder generalized Schur form |
| :+1: | tgevc | Generalized eigenvectors of a triangular pair |
| :+1: | trsna | Condition numbers of Schur form eigenvalues/eigenvectors |
| :+1: | sytrs | Solve with symmetric factors |
| :+1: | hetrs | Solve with Hermitian factors |
| :+1: | syconv | Convert between LU and LDL^T factor forms |
| :+1: | syswapr | Swap rows/columns of a symmetric matrix |
| :+1: | heswapr | Swap rows/columns of a Hermitian matrix |
| :+1: | syrfs | Refine solution and error bounds (symmetric indefinite) |
| :+1: | herfs | Refine solution and error bounds (Hermitian indefinite) |
| :+1: | trcon | Condition number estimate (triangular) |
| :+1: | tptrs | Solve with packed triangular matrix |
| :+1: | tpcon | Condition number estimate (packed triangular) |
| :+1: | tprfs | Error bounds for packed triangular solve |
| :+1: | tbrfs | Error bounds for banded triangular solve |
| :+1: | tbtrs | Solve with banded triangular matrix |
| :+1: | tbcon | Condition number estimate (banded triangular) |
| :+1: | gtrfs | Refine solution and error bounds (tridiagonal) |
| :+1: | tpttr | Packed to full triangular conversion |
| :+1: | trttp | Full to packed triangular conversion |
| :+1: | trtrs | Solve with triangular matrix |
| :+1: | trrfs | Error bounds for triangular solve |
| :+1: | trti2 | Inverse of a triangular matrix (unblocked) |
| :+1: | trtri | Inverse of a triangular matrix |

</details>

### Orthogonal / Unitary Factors

<details>
<summary>Click to expand</summary>

| Status | Name  | Description |
|--------|-------|-------------|
| :+1: | orgl2 | Generate Q from LQ2 (real) |
| :+1: | orglq | Generate Q from LQ (real) |
| :+1: | orgql | Generate Q from QL (real) |
| :+1: | org2l | Generate Q from QL (real, unblocked) |
| :+1: | orgbr | Generate Q\/P from bidiagonal reduction (real) |
| :+1: | orgqr | Generate Q from QR (real) |
| :+1: | orgtr | Generate Q from tridiagonal reduction (real) |
| :+1: | ormtr | Multiply by Q from tridiagonal reduction (real) |
| :+1: | orgrq | Generate Q from RQ (real) |
| :+1: | ormqr | Multiply by Q from QR (real) |
| :+1: | ormrq | Multiply by Q from RQ (real) |
| :+1: | ormrz | Multiply by Q from RZ (real) |
| :+1: | ormr3 | Multiply by Q from RZ (real, unblocked) |
| :+1: | ormlq | Multiply by Q from LQ (real) |
| :+1: | ormql | Multiply by Q from QL (real) |
| :+1: | org2r | Generate Q from QR2 (real) |
| :+1: | orm2r | Multiply by Q from QR2 (real) |
| :+1: | orm2l | Multiply by Q from QL (real, unblocked) |
| :+1: | orml2 | Multiply by Q from LQ (real, unblocked) |
| :+1: | orgr2 | Generate Q from RQ2 (real) |
| :+1: | ormr2 | Multiply by Q from RQ2 (real) |
| :+1: | ungl2 | Generate Q from LQ2 (complex) |
| :+1: | unglq | Generate Q from LQ (complex) |
| :+1: | ungql | Generate Q from QL (complex) |
| :+1: | ung2l | Generate Q from QL (complex, unblocked) |
| :+1: | ungbr | Generate Q\/P from bidiagonal reduction (complex) |
| :+1: | ungqr | Generate Q from QR (complex) |
| :+1: | ungtr | Generate Q from tridiagonal reduction (complex) |
| :+1: | unmtr | Multiply by Q from tridiagonal reduction (complex) |
| :+1: | ungrq | Generate Q from RQ (complex) |
| :+1: | unmqr | Multiply by Q from QR (complex) |
| :+1: | unmrq | Multiply by Q from RQ (complex) |
| :+1: | unmrz | Multiply by Q from RZ (complex) |
| :+1: | unmr3 | Multiply by Q from RZ (complex, unblocked) |
| :+1: | unmlq | Multiply by Q from LQ (complex) |
| :+1: | unmql | Multiply by Q from QL (complex) |
| :+1: | ung2r | Generate Q from QR2 (complex) |
| :+1: | unm2r | Multiply by Q from QR2 (complex) |
| :+1: | unm2l | Multiply by Q from QL (complex, unblocked) |
| :+1: | unml2 | Multiply by Q from LQ (complex, unblocked) |
| :+1: | ungr2 | Generate Q from RQ2 (complex) |
| :+1: | unmr2 | Multiply by Q from RQ2 (complex) |

</details>

### Eigenvalues and SVD

<details>
<summary>Click to expand</summary>

| Status | Name  | Description |
|--------|-------|-------------|
| :+1: | gebal | Balancing permutation and scaling |
| :+1: | gebrd | Bidiagonal reduction |
| :+1: | gebd2 | Bidiagonal reduction (unblocked) |
| :+1: | gebak | Back-transform balanced eigenvectors |
| :+1: | ggbak | Back-transform balanced pencil eigenvectors |
| :+1: | ggbal | Balance matrix pair |
| :+1: | gghrd | Generalized Hessenberg reduction |
| :+1: | geev  | General eigenvalues and eigenvectors |
| :+1: | geevx | Expert general eigenvalues/eigenvectors with condition numbers |
| :+1: | gehd2 | Hessenberg reduction (unblocked) |
| :+1: | gehrd | Hessenberg reduction |
| :+1: | hseqr | Schur factorization of Hessenberg matrix |
| :+1: | hgeqz | Generalized Schur factorization of Hessenberg-triangular pair |
| :+1: | orghr | Generate Q from Hessenberg reduction (real) |
| :+1: | ormbr | Multiply by Q\/P from bidiagonal reduction (real) |
| :+1: | ormhr | Multiply by Q from Hessenberg reduction (real) |
| :+1: | unghr | Generate Q from Hessenberg reduction (complex) |
| :+1: | unmbr | Multiply by Q\/P from bidiagonal reduction (complex) |
| :+1: | unmhr | Multiply by Q from Hessenberg reduction (complex) |
| :+1: | gesdd | Singular value decomposition (divide & conquer) |
| :+1: | gesvd | Singular value decomposition |
| :+1: | gejsv | Jacobi SVD with preconditioning |
| :+1: | gesvj | Jacobi SVD |
| :+1: | gesvdx | Selected singular values/vectors (SVD, expert) |
| :+1: | bdsdc | Bidiagonal SVD (divide and conquer) |
| :+1: | bdsqr | Bidiagonal SVD (computational core) |
| :+1: | ggev  | Generalized eigenvalues and eigenvectors |
| :+1: | ggevx | Expert generalized eigenvalues/eigenvectors with condition numbers |
| :+1: | ggqrf | Generalized QR factorization |
| :+1: | ggrqf | Generalized RQ factorization |
| :+1: | hbev  | Hermitian band eigenvalues |
| :+1: | sbevx | Selected eigenvalues/vectors (symmetric banded, expert) |
| :+1: | hbevx | Selected eigenvalues/vectors (Hermitian banded, expert) |
| :+1: | sbgvx | Selected eigenvalues/vectors (symmetric banded generalized, expert) |
| :+1: | hbgvx | Selected eigenvalues/vectors (Hermitian banded generalized, expert) |
| :+1: | sbevd | All eigenvalues/vectors (symmetric banded, divide and conquer) |
| :+1: | hbevd | All eigenvalues/vectors (Hermitian banded, divide and conquer) |
| :+1: | sbgvd | Generalized eigenproblem (banded, divide and conquer) |
| :+1: | hbgvd | Generalized Hermitian eigenproblem (banded, divide and conquer) |
| :+1: | heev  | Hermitian eigenvalues |
| :+1: | heevd | Hermitian eigenvalues (divide & conquer) |
| :+1: | hpevd | All eigenvalues/vectors (Hermitian packed, divide and conquer) |
| :+1: | spevd | All eigenvalues/vectors (symmetric packed, divide and conquer) |
| :+1: | syevd | Symmetric eigenvalues (divide & conquer) |
| :+1: | hegv  | Generalized Hermitian eigenproblem |
| :+1: | hegvx | Selected eigenvalues/vectors (Hermitian generalized, expert) |
| :+1: | sygvx | Selected eigenvalues/vectors (symmetric generalized, expert) |
| :+1: | hegst | Reduce generalized eigenproblem to standard form |
| :+1: | sygst | Reduce generalized eigenproblem to standard form |
| :+1: | hegvd | Generalized Hermitian eigenproblem (D\&C) |
| :+1: | sbgv | Generalized eigenvalues/vectors (symmetric banded) |
| :+1: | hbgv | Generalized eigenvalues/vectors (Hermitian banded) |
| :+1: | sygvd | Generalized symmetric eigenproblem (D\&C) |
| :+1: | spgv  | Generalized symmetric eigenproblem (packed) |
| :+1: | hpgv  | Generalized Hermitian eigenproblem (packed) |
| :+1: | spgvd | Generalized symmetric eigenproblem (packed, divide and conquer) |
| :+1: | hpgvd | Generalized Hermitian eigenproblem (packed, divide and conquer) |
| :+1: | spgst | Reduce generalized eigenproblem to standard form (packed) |
| :+1: | hpgst | Reduce generalized eigenproblem to standard form (packed Hermitian) |
| :+1: | sbgst | Reduce generalized eigenproblem to standard form (banded) |
| :+1: | hbgst | Reduce generalized eigenproblem to standard form (banded Hermitian) |
| :+1: | sygv  | Generalized symmetric eigenproblem |
| :+1: | heevr | Hermitian eigenvalues (relatively robust) |
| :+1: | syevr | Symmetric eigenvalues (relatively robust) |
| f77 | heevx | Hermitian eigenvalues (expert) |
| :+1: | hpev  | Hermitian packed eigenvalues |
| :+1: | hpevx | Selected eigenvalues/vectors (Hermitian packed, expert) |
| :+1: | spevx | Selected eigenvalues/vectors (symmetric packed, expert) |
| :+1: | spgvx | Selected eigenvalues/vectors (packed generalized symmetric, expert) |
| :+1: | hpgvx | Selected eigenvalues/vectors (packed generalized Hermitian, expert) |
| :+1: | sbev  | Symmetric band eigenvalues |
| :+1: | spev  | Symmetric packed eigenvalues |
| :+1: | steqr | Eigenvalues/vectors of tridiagonal (QL/QR) |
| :+1: | sterf | Eigenvalues of tridiagonal (no vectors) |
| :+1: | pteqr | Eigenvalues/vectors of SPD tridiagonal |
| :+1: | stedc | Eigenvalues/vectors of tridiagonal (D\&C) |
| :+1: | stev  | Symmetric tridiagonal eigenvalues |
| :+1: | stevd | Eigenvalues/vectors of tridiagonal (D\&C driver) |
| :+1: | stevr | Selected eigenvalues/vectors (symmetric tridiagonal, MRRR) |
| :+1: | bdsvdx | Selected singular values/vectors (bidiagonal) |
| :+1: | stevx | Selected eigenvalues/vectors (symmetric tridiagonal, expert) |
| :+1: | syev  | Symmetric eigenvalues |
| :+1: | syevx | Selected eigenvalues/vectors (symmetric, expert) |

</details>

### Least Squares

<details>
<summary>Click to expand</summary>

| Status | Name   | Description |
|--------|--------|-------------|
| :+1: | gels   | Least squares (QR/LQ) |
| f77 | gelst  | Least squares (QR/LQ, T matrix) |
| f77 | gelss  | Least squares (SVD, QR iteration) |
| f77 | gelsd  | Least squares (SVD, divide & conquer) |
| f77 | gelsy  | Least squares (complete orthogonal) |
| f77 | getsls | Least squares (tall-skinny QR/LQ) |
| f77 | gglse  | Equality-constrained least squares |
| f77 | ggglm  | Gauss-Markov linear model |

</details>

### Auxiliary

| Name      | Types | Description |
|-----------|-------|-------------|
| mfi_lartg | s, d, c, z | Generate plane rotation |
| mfi_lartgp | s, d | Generate plane rotation (non-negative diagonal) |
| mfi_lartv | s, d, c, z | Apply vector of plane rotations |
| mfi_lapy2 | s, d | Safe sqrt(x^2 + y^2) |
| mfi_lapy3 | s, d | Safe sqrt(x^2 + y^2 + z^2) |
| mfi_latrs | s, d, c, z | Solve triangular system with scaling |
| mfi_latbs | s, d, c, z | Solve triangular band system with scaling |
| mfi_larfg | s, d, c, z | Generate Householder reflector |
| mfi_larf | s, d, c, z | Apply Householder reflector |
| mfi_lacpy | s, d, c, z | Copy a matrix |
| mfi_lacgv | c, z | Conjugate a complex vector |
| mfi_lacrt | c, z | Apply plane rotation to complex vectors |
| mfi_lacrm | c, z | Complex matrix times real matrix |
| mfi_larcm | c, z | Real matrix times complex matrix |
| mfi_laset | s, d, c, z | Initialize a matrix |
| mfi_lascl | s, d, c, z | Scale a matrix safely |
| mfi_lanst | s, d | Symmetric tridiagonal matrix norm |
| mfi_lanht | c, z | Tridiagonal matrix norm (Hermitian) |
| mfi_langt | s, d, c, z | General tridiagonal matrix norm |
| mfi_lanhs | s, d, c, z | Upper Hessenberg matrix norm |
| mfi_lantp | s, d, c, z | Triangular packed matrix norm |
| mfi_lantr | s, d, c, z | Triangular/trapezoidal matrix norm |
| mfi_lantb | s, d, c, z | Triangular band matrix norm |
| mfi_langb | s, d, c, z | General band matrix norm |
| mfi_lansb | s, d, c, z | Symmetric band matrix norm |
| mfi_lanhb | c, z | Hermitian band matrix norm |
| mfi_lansp | s, d, c, z | Symmetric packed matrix norm |
| mfi_lange | s, d, c, z | General matrix norm |
| mfi_lansf | s, d | Symmetric RFP matrix norm |
| mfi_lanhp | c, z | Hermitian packed matrix norm |
| mfi_lanhf | c, z | Hermitian RFP matrix norm |
| mfi_lansy | s, d, c, z | Symmetric matrix norm |
| mfi_lanhe | c, z | Hermitian matrix norm |
| mfi_tfttp | s, d, c, z | RFP to packed conversion |
| mfi_tpttf | s, d, c, z | Packed to RFP conversion |
| mfi_tfttr | s, d, c, z | RFP to full conversion |
| mfi_trttf | s, d, c, z | Full to RFP conversion |
| mfi_sfrk | s, d | Rank-k update in RFP storage |
| mfi_hfrk | c, z | Hermitian rank-k update in RFP storage |
| mfi_tftri | s, d, c, z | Inverse of an RFP triangular matrix |
| mfi_laswp | s, d, c, z | Apply row interchanges |
