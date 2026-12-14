module f77_lapack_pttrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for PTTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_pttrs]], [[spttrs]], [[dpttrs]], [[cpttrs]], [[zpttrs]].
interface f77_pttrs
!> Original interface for SPTTRS
!> See also: [[mfi_pttrs]], [[pttrs]].
!> SPTTRS solves a tridiagonal system using the Cholesky factors
!> computed by ?pttrf.
pure subroutine spttrs(n, nrhs, d, e, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: e(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPTTRS
!> See also: [[mfi_pttrs]], [[pttrs]].
!> DPTTRS solves a tridiagonal system using the Cholesky factors
!> computed by ?pttrf.
pure subroutine dpttrs(n, nrhs, d, e, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: e(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPTTRS
!> See also: [[mfi_pttrs]], [[pttrs]].
!> CPTTRS solves a tridiagonal system using the Cholesky factors
!> computed by ?pttrf.
pure subroutine cpttrs(uplo, n, nrhs, d, e, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: e(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    character, intent(in) :: uplo
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPTTRS
!> See also: [[mfi_pttrs]], [[pttrs]].
!> ZPTTRS solves a tridiagonal system using the Cholesky factors
!> computed by ?pttrf.
pure subroutine zpttrs(uplo, n, nrhs, d, e, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: e(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    character, intent(in) :: uplo
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

