module f77_lapack_sycon
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYCON.
!> Supports s, d.
!> See also: [[mfi_sycon]], [[ssycon]], [[dsycon]].
interface f77_sycon
!> Original interface for SSYCON
!> See also: [[mfi_sycon]], [[sycon]].
!> SSYCON estimates the reciprocal condition number of a
!> symmetric matrix using the factorization from ?sytrf.
pure subroutine ssycon(uplo, n, a, lda, ipiv, anorm, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DSYCON
!> See also: [[mfi_sycon]], [[sycon]].
!> DSYCON estimates the reciprocal condition number of a
!> symmetric matrix using the factorization from ?sytrf.
pure subroutine dsycon(uplo, n, a, lda, ipiv, anorm, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

