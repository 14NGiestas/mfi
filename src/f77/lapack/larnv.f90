module f77_lapack_larnv
    use iso_fortran_env
    implicit none

!> Generic old style interface for LARNV.
!> Supports s, d, c, z.
!> See also: [[mfi_larnv]], [[slarnv]], [[dlarnv]], [[clarnv]], [[zlarnv]].
interface f77_larnv
!> Original interface for SLARNV
!> See also: [[mfi_larnv]], [[larnv]].
!> SLARNV returns a vector of n random numbers from a uniform or normal distribution.
pure subroutine slarnv(idist, iseed, n, x)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: idist
    integer, intent(in) :: n
    integer, intent(inout) :: iseed(4)
    real(REAL32), intent(out) :: x(*)
end subroutine
!> Original interface for DLARNV
!> See also: [[mfi_larnv]], [[larnv]].
!> DLARNV returns a vector of n random numbers from a uniform or normal distribution.
pure subroutine dlarnv(idist, iseed, n, x)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: idist
    integer, intent(in) :: n
    integer, intent(inout) :: iseed(4)
    real(REAL64), intent(out) :: x(*)
end subroutine
!> Original interface for CLARNV
!> See also: [[mfi_larnv]], [[larnv]].
!> CLARNV returns a vector of n random numbers from a uniform or normal distribution.
pure subroutine clarnv(idist, iseed, n, x)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: idist
    integer, intent(in) :: n
    integer, intent(inout) :: iseed(4)
    complex(REAL32), intent(out) :: x(*)
end subroutine
!> Original interface for ZLARNV
!> See also: [[mfi_larnv]], [[larnv]].
!> ZLARNV returns a vector of n random numbers from a uniform or normal distribution.
pure subroutine zlarnv(idist, iseed, n, x)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: idist
    integer, intent(in) :: n
    integer, intent(inout) :: iseed(4)
    complex(REAL64), intent(out) :: x(*)
end subroutine
end interface
end module

