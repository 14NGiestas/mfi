module f77_lapack_sterf
    use iso_fortran_env
    implicit none

!> Generic old style interface for STERF.
!> Supports s, d.
!> See also: [[mfi_sterf]], [[ssterf]], [[dsterf]].
interface f77_sterf
!> Original interface for SSTERF
!> See also: [[mfi_sterf]], [[sterf]].
!> SSTERF computes all eigenvalues of a real symmetric tridiagonal
!> matrix using the Pal-Walker-Kahan variant of the QL/QR algorithm.
pure subroutine ssterf(n, d, e, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DSTERF
!> See also: [[mfi_sterf]], [[sterf]].
!> DSTERF computes all eigenvalues of a real symmetric tridiagonal
!> matrix using the Pal-Walker-Kahan variant of the QL/QR algorithm.
pure subroutine dsterf(n, d, e, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

