module f77_lapack_sbgvd
    use iso_fortran_env
    implicit none

!> Generic old style interface for SBGVD.
!> Supports s, d.
!> See also: [[mfi_sbgvd]], [[ssbgvd]], [[dsbgvd]].
interface f77_sbgvd
!> Original interface for SSBGVD
!> See also: [[mfi_sbgvd]], [[sbgvd]].
!> SSBGVD computes all eigenvalues and, optionally, eigenvectors
!> of a generalized symmetric (or Hermitian) definite eigenproblem with A
!> and B both band matrices, using divide and conquer.
pure subroutine ssbgvd(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, &
                         iwork, liwork, info)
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
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: bb(ldbb,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSBGVD
!> See also: [[mfi_sbgvd]], [[sbgvd]].
!> DSBGVD computes all eigenvalues and, optionally, eigenvectors
!> of a generalized symmetric (or Hermitian) definite eigenproblem with A
!> and B both band matrices, using divide and conquer.
pure subroutine dsbgvd(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, &
                         iwork, liwork, info)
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
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: bb(ldbb,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

