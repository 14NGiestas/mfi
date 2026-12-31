module f77_lapack_lapy2
    use iso_fortran_env
    implicit none

!> Generic old style interface for LAPY2.
!> Supports s, d.
!> See also: [[mfi_lapy2]], [[slapy2]], [[dlapy2]].
interface f77_lapy2
!> Original interface for SLAPY2
!> See also: [[mfi_lapy2]], [[lapy2]].
!> SLAPY2 returns sqrt(x**2 + y**2), avoiding unnecessary overflow/underflow.
pure function slapy2(x, y)
    import :: REAL32
    real(REAL32) :: slapy2
    real(REAL32), intent(in) :: x
    real(REAL32), intent(in) :: y
end function
!> Original interface for DLAPY2
!> See also: [[mfi_lapy2]], [[lapy2]].
!> DLAPY2 returns sqrt(x**2 + y**2), avoiding unnecessary overflow/underflow.
pure function dlapy2(x, y)
    import :: REAL64
    real(REAL64) :: dlapy2
    real(REAL64), intent(in) :: x
    real(REAL64), intent(in) :: y
end function
end interface
end module

