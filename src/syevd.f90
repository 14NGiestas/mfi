module f77_lapack_syevd
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYEVD.
!> Supports s, d.
!> See also: [[mfi_syevd]], [[ssyevd]], [[dsyevd]].
interface f77_syevd
!> Original interface for SSYEVD
!> See also: [[mfi_syevd]], [[syevd]].
pure subroutine ssyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    real(REAL32), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
end subroutine
!> Original interface for DSYEVD
!> See also: [[mfi_syevd]], [[syevd]].
pure subroutine dsyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    real(REAL64), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
end subroutine
end interface
end module

