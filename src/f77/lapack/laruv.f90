module f77_lapack_laruv
    use iso_fortran_env
    implicit none

!> Generic old style interface for LARUV.
!> Supports s, d.
!> See also: [[mfi_laruv]], [[slaruv]], [[dlaruv]].
interface f77_laruv
!> Original interface for SLARUV
!> See also: [[mfi_laruv]], [[laruv]].
!> SLARUV returns a vector of n random real numbers from a uniform (0,1) distribution.
pure subroutine slaruv(iseed, n, x)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(inout) :: iseed(4)
    integer, intent(in) :: n
    real(REAL32), intent(out) :: x(*)
end subroutine
!> Original interface for DLARUV
!> See also: [[mfi_laruv]], [[laruv]].
!> DLARUV returns a vector of n random real numbers from a uniform (0,1) distribution.
pure subroutine dlaruv(iseed, n, x)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(inout) :: iseed(4)
    integer, intent(in) :: n
    real(REAL64), intent(out) :: x(*)
end subroutine
end interface
end module

