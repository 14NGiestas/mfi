module f77_lapack_lantp
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANTP.
!> Supports s, d, c, z.
!> See also: [[mfi_lantp]], [[slantp]], [[dlantp]], [[clantp]], [[zlantp]].
interface f77_lantp
!> Original interface for SLANTP
!> See also: [[mfi_lantp]], [[lantp]].
!> SLANTP computes a norm of a triangular packed matrix.
pure function slantp(norm, uplo, diag, n, ap, work)
    import :: REAL32
    real(REAL32) :: slantp
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: n
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANTP
!> See also: [[mfi_lantp]], [[lantp]].
!> DLANTP computes a norm of a triangular packed matrix.
pure function dlantp(norm, uplo, diag, n, ap, work)
    import :: REAL64
    real(REAL64) :: dlantp
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: n
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: work(*)
end function
!> Original interface for CLANTP
!> See also: [[mfi_lantp]], [[lantp]].
!> CLANTP computes a norm of a triangular packed matrix.
pure function clantp(norm, uplo, diag, n, ap, work)
    import :: REAL32
    real(REAL32) :: clantp
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: n
    complex(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANTP
!> See also: [[mfi_lantp]], [[lantp]].
!> ZLANTP computes a norm of a triangular packed matrix.
pure function zlantp(norm, uplo, diag, n, ap, work)
    import :: REAL64
    real(REAL64) :: zlantp
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: n
    complex(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

