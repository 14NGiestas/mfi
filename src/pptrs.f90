module f77_lapack_pptrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for PPTRS.
!> Supports s, d, c, z.
!> See also: [[mfi_pptrs]], [[spptrs]], [[dpptrs]], [[cpptrs]], [[zpptrs]].
interface f77_pptrs
!> Original interface for SPPTRS
!> See also: [[mfi_pptrs]], [[pptrs]].
!> SPPTRS solves a positive definite system in packed storage
!> using the Cholesky factorization computed by ?pptrf.
pure subroutine spptrs(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPPTRS
!> See also: [[mfi_pptrs]], [[pptrs]].
!> DPPTRS solves a positive definite system in packed storage
!> using the Cholesky factorization computed by ?pptrf.
pure subroutine dpptrs(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPPTRS
!> See also: [[mfi_pptrs]], [[pptrs]].
!> CPPTRS solves a positive definite system in packed storage
!> using the Cholesky factorization computed by ?pptrf.
pure subroutine cpptrs(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ap(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPPTRS
!> See also: [[mfi_pptrs]], [[pptrs]].
!> ZPPTRS solves a positive definite system in packed storage
!> using the Cholesky factorization computed by ?pptrf.
pure subroutine zpptrs(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: ap(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

