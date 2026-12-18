module f77_lapack_hbgvd
    use iso_fortran_env
    implicit none

!> Generic old style interface for HBGVD.
!> Supports c, z.
!> See also: [[mfi_hbgvd]], [[chbgvd]], [[zhbgvd]].
interface f77_hbgvd
!> Original interface for CHBGVD
!> See also: [[mfi_hbgvd]], [[hbgvd]].
!> CHBGVD computes all eigenvalues and, optionally, eigenvectors
!> of a generalized symmetric (or Hermitian) definite eigenproblem with A
!> and B both band matrices, using divide and conquer.
pure subroutine chbgvd(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, &
                         rwork, lrwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: bb(ldbb,*)
    real(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(in) :: lrwork
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHBGVD
!> See also: [[mfi_hbgvd]], [[hbgvd]].
!> ZHBGVD computes all eigenvalues and, optionally, eigenvectors
!> of a generalized symmetric (or Hermitian) definite eigenproblem with A
!> and B both band matrices, using divide and conquer.
pure subroutine zhbgvd(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, &
                         rwork, lrwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: bb(ldbb,*)
    real(REAL64), intent(out) :: w(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(in) :: lrwork
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

