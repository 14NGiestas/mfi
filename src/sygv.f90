module f77_lapack_sygv
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYGV.
!> Supports s, d.
!> See also: [[mfi_sygv]], [[ssygv]], [[dsygv]].
interface f77_sygv
!> Original interface for SSYGV
!> See also: [[mfi_sygv]], [[sygv]].
pure subroutine ssygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: itype
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
    real(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for DSYGV
!> See also: [[mfi_sygv]], [[sygv]].
pure subroutine dsygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: itype
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
    real(REAL64), intent(inout) :: work(*)
end subroutine
end interface
end module

