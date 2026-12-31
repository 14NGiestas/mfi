module mfi_lapack_lapy2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LAPY2.
!> Supports s, d.
!> See also:
!> [[f77_lapy2:slapy2]], [[f77_lapy2:dlapy2]].
interface mfi_lapy2
    module procedure :: mfi_slapy2
    module procedure :: mfi_dlapy2
end interface

contains

!> Modern interface for [[f77_lapy2:f77_lapy2]].
!> See also: [[mfi_lapy2]], [[f77_lapy2]].
!> Returns `sqrt(x**2 + y**2)`, taking care to avoid unnecessary overflow and underflow.
pure function mfi_slapy2(x, y) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: x
    real(REAL32), intent(in) :: y
    real(REAL32) :: res
    res = f77_lapy2(x, y)
end function
!> Modern interface for [[f77_lapy2:f77_lapy2]].
!> See also: [[mfi_lapy2]], [[f77_lapy2]].
!> Returns `sqrt(x**2 + y**2)`, taking care to avoid unnecessary overflow and underflow.
pure function mfi_dlapy2(x, y) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: x
    real(REAL64), intent(in) :: y
    real(REAL64) :: res
    res = f77_lapy2(x, y)
end function
end module

