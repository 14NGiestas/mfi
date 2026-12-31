module f77_lapack_lacrt
    use iso_fortran_env
    implicit none

!> Generic old style interface for LACRT.
!> Supports c, z.
!> See also: [[mfi_lacrt]], [[clacrt]], [[zlacrt]].
interface f77_lacrt
!> Original interface for CLACRT
!> See also: [[mfi_lacrt]], [[lacrt]].
!> CLACRT applies a plane rotation to two complex vectors.
pure subroutine clacrt(n, cx, incx, cy, incy, c, s)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: n
    integer, intent(in) :: incx
    integer, intent(in) :: incy
    complex(REAL32), intent(in) :: c
    complex(REAL32), intent(in) :: s
    complex(REAL32), intent(inout) :: cx(*)
    complex(REAL32), intent(inout) :: cy(*)
end subroutine
!> Original interface for ZLACRT
!> See also: [[mfi_lacrt]], [[lacrt]].
!> ZLACRT applies a plane rotation to two complex vectors.
pure subroutine zlacrt(n, cx, incx, cy, incy, c, s)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: n
    integer, intent(in) :: incx
    integer, intent(in) :: incy
    complex(REAL64), intent(in) :: c
    complex(REAL64), intent(in) :: s
    complex(REAL64), intent(inout) :: cx(*)
    complex(REAL64), intent(inout) :: cy(*)
end subroutine
end interface
end module

