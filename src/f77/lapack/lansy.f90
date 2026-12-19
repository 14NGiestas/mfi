module f77_lapack_lansy
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANSY.
!> Supports s, d, c, z.
!> See also: [[mfi_lansy]], [[slansy]], [[dlansy]], [[clansy]], [[zlansy]].
interface f77_lansy
!> Original interface for SLANSY
!> See also: [[mfi_lansy]], [[lansy]].
!> SLANSY computes a norm of a symmetric/Hermitian matrix.
pure function slansy(norm, uplo, n, a, lda, work)
    import :: REAL32
    real(REAL32) :: slansy
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, lda
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANSY
!> See also: [[mfi_lansy]], [[lansy]].
!> DLANSY computes a norm of a symmetric/Hermitian matrix.
pure function dlansy(norm, uplo, n, a, lda, work)
    import :: REAL64
    real(REAL64) :: dlansy
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, lda
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: work(*)
end function
!> Original interface for CLANSY
!> See also: [[mfi_lansy]], [[lansy]].
!> CLANSY computes a norm of a symmetric/Hermitian matrix.
pure function clansy(norm, uplo, n, a, lda, work)
    import :: REAL32
    real(REAL32) :: clansy
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, lda
    complex(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANSY
!> See also: [[mfi_lansy]], [[lansy]].
!> ZLANSY computes a norm of a symmetric/Hermitian matrix.
pure function zlansy(norm, uplo, n, a, lda, work)
    import :: REAL64
    real(REAL64) :: zlansy
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, lda
    complex(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

