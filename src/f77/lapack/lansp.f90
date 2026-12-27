module f77_lapack_lansp
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANSP.
!> Supports s, d, c, z.
!> See also: [[mfi_lansp]], [[slansp]], [[dlansp]], [[clansp]], [[zlansp]].
interface f77_lansp
!> Original interface for SLANSP
!> See also: [[mfi_lansp]], [[lansp]].
!> SLANSP computes a norm of a symmetric (or Hermitian) packed matrix.
pure function slansp(norm, uplo, n, ap, work)
    import :: REAL32
    real(REAL32) :: slansp
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANSP
!> See also: [[mfi_lansp]], [[lansp]].
!> DLANSP computes a norm of a symmetric (or Hermitian) packed matrix.
pure function dlansp(norm, uplo, n, ap, work)
    import :: REAL64
    real(REAL64) :: dlansp
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: work(*)
end function
!> Original interface for CLANSP
!> See also: [[mfi_lansp]], [[lansp]].
!> CLANSP computes a norm of a symmetric (or Hermitian) packed matrix.
pure function clansp(norm, uplo, n, ap, work)
    import :: REAL32
    real(REAL32) :: clansp
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n
    complex(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANSP
!> See also: [[mfi_lansp]], [[lansp]].
!> ZLANSP computes a norm of a symmetric (or Hermitian) packed matrix.
pure function zlansp(norm, uplo, n, ap, work)
    import :: REAL64
    real(REAL64) :: zlansp
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n
    complex(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

