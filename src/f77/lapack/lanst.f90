module f77_lapack_lanst
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANST.
!> Supports s, d.
!> See also: [[mfi_lanst]], [[slanst]], [[dlanst]].
interface f77_lanst
!> Original interface for SLANST
!> See also: [[mfi_lanst]], [[lanst]].
!> SLANST computes a norm of a symmetric/Hermitian tridiagonal
!> matrix given by its diagonal and off-diagonal vectors.
pure function slanst(norm, n, d, e)
    import :: REAL32
    real(REAL32) :: slanst
    character, intent(in) :: norm
    integer, intent(in) :: n
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: e(*)
end function
!> Original interface for DLANST
!> See also: [[mfi_lanst]], [[lanst]].
!> DLANST computes a norm of a symmetric/Hermitian tridiagonal
!> matrix given by its diagonal and off-diagonal vectors.
pure function dlanst(norm, n, d, e)
    import :: REAL64
    real(REAL64) :: dlanst
    character, intent(in) :: norm
    integer, intent(in) :: n
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: e(*)
end function
end interface
end module

