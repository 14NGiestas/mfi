module f77_lapack_hegv
    use iso_fortran_env
    implicit none

!> Generic old style interface for HEGV.
!> Supports c, z.
!> See also: [[mfi_hegv]], [[chegv]], [[zhegv]].
interface f77_hegv
!> Original interface for CHEGV
!> See also: [[mfi_hegv]], [[hegv]].
pure subroutine chegv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: itype
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: rwork(*)
end subroutine
!> Original interface for ZHEGV
!> See also: [[mfi_hegv]], [[hegv]].
pure subroutine zhegv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: itype
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: rwork(*)
end subroutine
end interface
end module

