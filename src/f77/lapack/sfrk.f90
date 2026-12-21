module f77_lapack_sfrk
    use iso_fortran_env
    implicit none

!> Generic old style interface for SFRK.
!> Supports s, d.
!> See also: [[mfi_sfrk]], [[ssfrk]], [[dsfrk]].
interface f77_sfrk
!> Original interface for SSFRK
!> See also: [[mfi_sfrk]], [[sfrk]].
!> SSFRK performs a symmetric/Hermitian rank-k update in
!> rectangular full packed (RFP) storage.
pure subroutine ssfrk(transr, uplo, trans, n, k, alpha, a, lda, beta, c)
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
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(inout) :: c(*)
end subroutine
!> Original interface for DSFRK
!> See also: [[mfi_sfrk]], [[sfrk]].
!> DSFRK performs a symmetric/Hermitian rank-k update in
!> rectangular full packed (RFP) storage.
pure subroutine dsfrk(transr, uplo, trans, n, k, alpha, a, lda, beta, c)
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
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(inout) :: c(*)
end subroutine
end interface
end module

