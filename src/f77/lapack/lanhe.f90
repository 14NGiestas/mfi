module f77_lapack_lanhe
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANHE.
!> Supports c, z.
!> See also: [[mfi_lanhe]], [[clanhe]], [[zlanhe]].
interface f77_lanhe
!> Original interface for CLANHE
!> See also: [[mfi_lanhe]], [[lanhe]].
!> CLANHE computes a norm of a symmetric/Hermitian matrix.
pure function clanhe(norm, uplo, n, a, lda, work)
    import :: REAL32
    real(REAL32) :: clanhe
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, lda
    complex(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANHE
!> See also: [[mfi_lanhe]], [[lanhe]].
!> ZLANHE computes a norm of a symmetric/Hermitian matrix.
pure function zlanhe(norm, uplo, n, a, lda, work)
    import :: REAL64
    real(REAL64) :: zlanhe
    character, intent(in) :: norm, uplo
    integer, intent(in) :: n, lda
    complex(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

