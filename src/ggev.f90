module f77_lapack_ggev
    use iso_fortran_env
    implicit none

!> Generic old style interface for GGEV.
!> Supports s, d, c, z.
!> See also: [[mfi_ggev]], [[sggev]], [[dggev]], [[cggev]], [[zggev]].
interface f77_ggev
!> Original interface for SGGEV
!> See also: [[mfi_ggev]], [[ggev]].
!> SGGEV computes eigenvalues and, optionally, left and/or right
!> eigenvectors of a generalized eigenproblem \( A x = \lambda B x \).
pure subroutine sggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, vl, ldvl, vr, ldvr, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: alphar(*)
    real(REAL32), intent(out) :: alphai(*)
    real(REAL32), intent(out) :: beta(*)
    real(REAL32), intent(out) :: vl(ldvl,*)
    real(REAL32), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGGEV
!> See also: [[mfi_ggev]], [[ggev]].
!> DGGEV computes eigenvalues and, optionally, left and/or right
!> eigenvectors of a generalized eigenproblem \( A x = \lambda B x \).
pure subroutine dggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, vl, ldvl, vr, ldvr, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: alphar(*)
    real(REAL64), intent(out) :: alphai(*)
    real(REAL64), intent(out) :: beta(*)
    real(REAL64), intent(out) :: vl(ldvl,*)
    real(REAL64), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGGEV
!> See also: [[mfi_ggev]], [[ggev]].
!> CGGEV computes eigenvalues and, optionally, left and/or right
!> eigenvectors of a generalized eigenproblem \( A x = \lambda B x \).
!> RWORK is dimension (8*N).
pure subroutine cggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: alpha(*)
    complex(REAL32), intent(out) :: beta(*)
    complex(REAL32), intent(out) :: vl(ldvl,*)
    complex(REAL32), intent(out) :: vr(ldvr,*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGGEV
!> See also: [[mfi_ggev]], [[ggev]].
!> ZGGEV computes eigenvalues and, optionally, left and/or right
!> eigenvectors of a generalized eigenproblem \( A x = \lambda B x \).
!> RWORK is dimension (8*N).
pure subroutine zggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: alpha(*)
    complex(REAL64), intent(out) :: beta(*)
    complex(REAL64), intent(out) :: vl(ldvl,*)
    complex(REAL64), intent(out) :: vr(ldvr,*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
end interface
end module

