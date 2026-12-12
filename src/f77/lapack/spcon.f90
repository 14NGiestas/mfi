module f77_lapack_spcon
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPCON.
!> Supports s, d.
!> See also: [[mfi_spcon]], [[sspcon]], [[dspcon]].
interface f77_spcon
!> Original interface for SSPCON
!> See also: [[mfi_spcon]], [[spcon]].
!> SSPCON estimates the reciprocal condition number of a
!> symmetric/Hermitian indefinite matrix in packed storage.
pure subroutine sspcon(uplo, n, ap, ipiv, anorm, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ap(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DSPCON
!> See also: [[mfi_spcon]], [[spcon]].
!> DSPCON estimates the reciprocal condition number of a
!> symmetric/Hermitian indefinite matrix in packed storage.
pure subroutine dspcon(uplo, n, ap, ipiv, anorm, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ap(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

