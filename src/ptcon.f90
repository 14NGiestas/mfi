module f77_lapack_ptcon
    use iso_fortran_env
    implicit none

!> Generic old style interface for PTCON.
!> Supports s, d, c, z.
!> See also: [[mfi_ptcon]], [[sptcon]], [[dptcon]], [[cptcon]], [[zptcon]].
interface f77_ptcon
!> Original interface for SPTCON
!> See also: [[mfi_ptcon]], [[ptcon]].
!> SPTCON estimates the reciprocal condition number of a positive
!> definite tridiagonal matrix.
pure subroutine sptcon(n, d, e, anorm, rcond, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: e(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DPTCON
!> See also: [[mfi_ptcon]], [[ptcon]].
!> DPTCON estimates the reciprocal condition number of a positive
!> definite tridiagonal matrix.
pure subroutine dptcon(n, d, e, anorm, rcond, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: e(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CPTCON
!> See also: [[mfi_ptcon]], [[ptcon]].
!> CPTCON estimates the reciprocal condition number of a positive
!> definite tridiagonal matrix.
pure subroutine cptcon(n, d, e, anorm, rcond, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: e(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZPTCON
!> See also: [[mfi_ptcon]], [[ptcon]].
!> ZPTCON estimates the reciprocal condition number of a positive
!> definite tridiagonal matrix.
pure subroutine zptcon(n, d, e, anorm, rcond, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: e(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

