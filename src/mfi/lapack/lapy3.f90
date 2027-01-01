module mfi_lapack_lapy3
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LAPY3.
!> Supports s, d.
!> See also:
!> [[f77_lapy3:slapy3]], [[f77_lapy3:dlapy3]].
interface mfi_lapy3
    module procedure :: mfi_slapy3
    module procedure :: mfi_dlapy3
end interface

contains

!> Modern interface for [[f77_lapy3:f77_lapy3]].
!> See also: [[mfi_lapy3]], [[f77_lapy3]].
!> Returns `sqrt(x**2 + y**2 + z**2)`, taking care to avoid unnecessary overflow and underflow.
pure function mfi_slapy3(x, y, z) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: x
    real(REAL32), intent(in) :: y
    real(REAL32), intent(in) :: z
    real(REAL32) :: res
    res = f77_lapy3(x, y, z)
end function
!> Modern interface for [[f77_lapy3:f77_lapy3]].
!> See also: [[mfi_lapy3]], [[f77_lapy3]].
!> Returns `sqrt(x**2 + y**2 + z**2)`, taking care to avoid unnecessary overflow and underflow.
pure function mfi_dlapy3(x, y, z) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: x
    real(REAL64), intent(in) :: y
    real(REAL64), intent(in) :: z
    real(REAL64) :: res
    res = f77_lapy3(x, y, z)
end function
end module

