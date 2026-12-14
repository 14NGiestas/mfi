module f77_lapack_hegvd
    use iso_fortran_env
    implicit none

!> Generic old style interface for HEGVD.
!> Supports c, z.
!> See also: [[mfi_hegvd]], [[chegvd]], [[zhegvd]].
interface f77_hegvd
!> Original interface for CHEGVD
!> See also: [[mfi_hegvd]], [[hegvd]].
!> CHEGVD computes all eigenvalues and, optionally, eigenvectors of
!> a generalized symmetric/Hermitian eigenproblem using divide and conquer.
pure subroutine chegvd(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, lrwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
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
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(in) :: lrwork
    integer, intent(inout) :: iwork(*)
end subroutine
!> Original interface for ZHEGVD
!> See also: [[mfi_hegvd]], [[hegvd]].
!> ZHEGVD computes all eigenvalues and, optionally, eigenvectors of
!> a generalized symmetric/Hermitian eigenproblem using divide and conquer.
pure subroutine zhegvd(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, lrwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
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
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(in) :: lrwork
    integer, intent(inout) :: iwork(*)
end subroutine
end interface
end module

