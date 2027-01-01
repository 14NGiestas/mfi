module f77_lapack_lapy3
    use iso_fortran_env
    implicit none

!> Generic old style interface for LAPY3.
!> Supports s, d.
!> See also: [[mfi_lapy3]], [[slapy3]], [[dlapy3]].
interface f77_lapy3
!> Original interface for SLAPY3
!> See also: [[mfi_lapy3]], [[lapy3]].
!> SLAPY3 returns sqrt(x**2 + y**2 + z**2), avoiding unnecessary overflow/underflow.
pure function slapy3(x, y, z)
    import :: REAL32
    real(REAL32) :: slapy3
    real(REAL32), intent(in) :: x
    real(REAL32), intent(in) :: y
    real(REAL32), intent(in) :: z
end function
!> Original interface for DLAPY3
!> See also: [[mfi_lapy3]], [[lapy3]].
!> DLAPY3 returns sqrt(x**2 + y**2 + z**2), avoiding unnecessary overflow/underflow.
pure function dlapy3(x, y, z)
    import :: REAL64
    real(REAL64) :: dlapy3
    real(REAL64), intent(in) :: x
    real(REAL64), intent(in) :: y
    real(REAL64), intent(in) :: z
end function
end interface
end module

