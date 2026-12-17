module f77_lapack_ptsv
    use iso_fortran_env
    implicit none

!> Generic old style interface for PTSV.
!> Supports s, d, c, z.
!> See also: [[mfi_ptsv]], [[sptsv]], [[dptsv]], [[cptsv]], [[zptsv]].
interface f77_ptsv
!> Original interface for SPTSV
!> See also: [[mfi_ptsv]], [[ptsv]].
!> SPTSV solves a tridiagonal system of linear equations
!> \( A X = B \) with a positive definite matrix A.
pure subroutine sptsv(n, nrhs, d, e, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPTSV
!> See also: [[mfi_ptsv]], [[ptsv]].
!> DPTSV solves a tridiagonal system of linear equations
!> \( A X = B \) with a positive definite matrix A.
pure subroutine dptsv(n, nrhs, d, e, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPTSV
!> See also: [[mfi_ptsv]], [[ptsv]].
!> CPTSV solves a tridiagonal system of linear equations
!> \( A X = B \) with a positive definite matrix A.
pure subroutine cptsv(n, nrhs, d, e, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(inout) :: e(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPTSV
!> See also: [[mfi_ptsv]], [[ptsv]].
!> ZPTSV solves a tridiagonal system of linear equations
!> \( A X = B \) with a positive definite matrix A.
pure subroutine zptsv(n, nrhs, d, e, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(inout) :: e(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

