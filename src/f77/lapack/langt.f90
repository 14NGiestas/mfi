module f77_lapack_langt
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANGT.
!> Supports s, d, c, z.
!> See also: [[mfi_langt]], [[slangt]], [[dlangt]], [[clangt]], [[zlangt]].
interface f77_langt
!> Original interface for SLANGT
!> See also: [[mfi_langt]], [[langt]].
!> SLANGT computes a norm of a general tridiagonal matrix
!> given by its lower diagonal, diagonal and upper diagonal vectors.
pure function slangt(norm, n, dl, d, du)
    import :: REAL32
    real(REAL32) :: slangt
    character, intent(in) :: norm
    integer, intent(in) :: n
    real(REAL32), intent(in) :: dl(*), d(*), du(*)
end function
!> Original interface for DLANGT
!> See also: [[mfi_langt]], [[langt]].
!> DLANGT computes a norm of a general tridiagonal matrix
!> given by its lower diagonal, diagonal and upper diagonal vectors.
pure function dlangt(norm, n, dl, d, du)
    import :: REAL64
    real(REAL64) :: dlangt
    character, intent(in) :: norm
    integer, intent(in) :: n
    real(REAL64), intent(in) :: dl(*), d(*), du(*)
end function
!> Original interface for CLANGT
!> See also: [[mfi_langt]], [[langt]].
!> CLANGT computes a norm of a general tridiagonal matrix
!> given by its lower diagonal, diagonal and upper diagonal vectors.
pure function clangt(norm, n, dl, d, du)
    import :: REAL32
    real(REAL32) :: clangt
    character, intent(in) :: norm
    integer, intent(in) :: n
    complex(REAL32), intent(in) :: dl(*), d(*), du(*)
end function
!> Original interface for ZLANGT
!> See also: [[mfi_langt]], [[langt]].
!> ZLANGT computes a norm of a general tridiagonal matrix
!> given by its lower diagonal, diagonal and upper diagonal vectors.
pure function zlangt(norm, n, dl, d, du)
    import :: REAL64
    real(REAL64) :: zlangt
    character, intent(in) :: norm
    integer, intent(in) :: n
    complex(REAL64), intent(in) :: dl(*), d(*), du(*)
end function
end interface
end module

