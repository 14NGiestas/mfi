module f77_lapack_sygvd
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYGVD.
!> Supports s, d.
!> See also: [[mfi_sygvd]], [[ssygvd]], [[dsygvd]].
interface f77_sygvd
!> Original interface for SSYGVD
!> See also: [[mfi_sygvd]], [[sygvd]].
!> SSYGVD computes all eigenvalues and, optionally, eigenvectors of
!> a generalized symmetric/Hermitian eigenproblem using divide and conquer.
pure subroutine ssygvd(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: itype
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    integer, intent(inout) :: iwork(*)
end subroutine
!> Original interface for DSYGVD
!> See also: [[mfi_sygvd]], [[sygvd]].
!> DSYGVD computes all eigenvalues and, optionally, eigenvectors of
!> a generalized symmetric/Hermitian eigenproblem using divide and conquer.
pure subroutine dsygvd(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: itype
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    integer, intent(inout) :: iwork(*)
end subroutine
end interface
end module

