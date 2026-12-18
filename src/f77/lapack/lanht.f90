module f77_lapack_lanht
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANHT.
!> Supports c, z.
!> See also: [[mfi_lanht]], [[clanht]], [[zlanht]].
interface f77_lanht
!> Original interface for CLANHT
!> See also: [[mfi_lanht]], [[lanht]].
!> CLANHT computes a norm of a symmetric/Hermitian tridiagonal
!> matrix given by its diagonal and off-diagonal vectors.
pure function clanht(norm, n, d, e)
    import :: REAL32
    real(REAL32) :: clanht
    character, intent(in) :: norm
    integer, intent(in) :: n
    real(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: e(*)
end function
!> Original interface for ZLANHT
!> See also: [[mfi_lanht]], [[lanht]].
!> ZLANHT computes a norm of a symmetric/Hermitian tridiagonal
!> matrix given by its diagonal and off-diagonal vectors.
pure function zlanht(norm, n, d, e)
    import :: REAL64
    real(REAL64) :: zlanht
    character, intent(in) :: norm
    integer, intent(in) :: n
    real(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: e(*)
end function
end interface
end module

