module f77_lapack_hfrk
    use iso_fortran_env
    implicit none

!> Generic old style interface for HFRK.
!> Supports c, z.
!> See also: [[mfi_hfrk]], [[chfrk]], [[zhfrk]].
interface f77_hfrk
!> Original interface for CHFRK
!> See also: [[mfi_hfrk]], [[hfrk]].
!> CHFRK performs a symmetric/Hermitian rank-k update in
!> rectangular full packed (RFP) storage.
pure subroutine chfrk(transr, uplo, trans, n, k, alpha, a, lda, beta, c)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    real(REAL32), intent(in) :: alpha
    real(REAL32), intent(in) :: beta
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(inout) :: c(*)
end subroutine
!> Original interface for ZHFRK
!> See also: [[mfi_hfrk]], [[hfrk]].
!> ZHFRK performs a symmetric/Hermitian rank-k update in
!> rectangular full packed (RFP) storage.
pure subroutine zhfrk(transr, uplo, trans, n, k, alpha, a, lda, beta, c)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    character, intent(in) :: trans
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    real(REAL64), intent(in) :: alpha
    real(REAL64), intent(in) :: beta
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(inout) :: c(*)
end subroutine
end interface
end module

