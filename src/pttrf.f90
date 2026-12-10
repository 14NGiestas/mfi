module f77_lapack_pttrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for PTTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_pttrf]], [[spttrf]], [[dpttrf]], [[cpttrf]], [[zpttrf]].
interface f77_pttrf
!> Original interface for SPTTRF
!> See also: [[mfi_pttrf]], [[pttrf]].
!> SPTTRF computes the Cholesky factorization of a positive
!> definite tridiagonal matrix.
pure subroutine spttrf(n, d, e, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DPTTRF
!> See also: [[mfi_pttrf]], [[pttrf]].
!> DPTTRF computes the Cholesky factorization of a positive
!> definite tridiagonal matrix.
pure subroutine dpttrf(n, d, e, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CPTTRF
!> See also: [[mfi_pttrf]], [[pttrf]].
!> CPTTRF computes the Cholesky factorization of a positive
!> definite tridiagonal matrix.
pure subroutine cpttrf(n, d, e, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZPTTRF
!> See also: [[mfi_pttrf]], [[pttrf]].
!> ZPTTRF computes the Cholesky factorization of a positive
!> definite tridiagonal matrix.
pure subroutine zpttrf(n, d, e, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

