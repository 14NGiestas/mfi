module f77_lapack_sysv
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYSV.
!> Supports s, d, c, z.
!> See also: [[mfi_sysv]], [[ssysv]], [[dsysv]], [[csysv]], [[zsysv]].
interface f77_sysv
!> Original interface for SSYSV
!> See also: [[mfi_sysv]], [[sysv]].
!> SSYSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric indefinite matrix.
pure subroutine ssysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DSYSV
!> See also: [[mfi_sysv]], [[sysv]].
!> DSYSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric indefinite matrix.
pure subroutine dsysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CSYSV
!> See also: [[mfi_sysv]], [[sysv]].
!> CSYSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric indefinite matrix.
pure subroutine csysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZSYSV
!> See also: [[mfi_sysv]], [[sysv]].
!> ZSYSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric indefinite matrix.
pure subroutine zsysv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
end module

