module f77_lapack_sytrd
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYTRD.
!> Supports s, d.
!> See also: [[mfi_sytrd]], [[ssytrd]], [[dsytrd]].
interface f77_sytrd
!> Original interface for SSYTRD
!> See also: [[mfi_sytrd]], [[sytrd]].
!> SSYTRD reduces a symmetric/Hermitian matrix to tridiagonal form.
pure subroutine ssytrd(uplo, n, a, lda, d, e, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: tau(*)
    real(REAL32), intent(out) :: d(*)
    real(REAL32), intent(out) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DSYTRD
!> See also: [[mfi_sytrd]], [[sytrd]].
!> DSYTRD reduces a symmetric/Hermitian matrix to tridiagonal form.
pure subroutine dsytrd(uplo, n, a, lda, d, e, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: tau(*)
    real(REAL64), intent(out) :: d(*)
    real(REAL64), intent(out) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

