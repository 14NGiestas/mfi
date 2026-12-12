module f77_lapack_syev
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYEV.
!> Supports s, d.
!> See also: [[mfi_syev]], [[ssyev]], [[dsyev]].
interface f77_syev
!> Original interface for SSYEV
!> See also: [[mfi_syev]], [[syev]].
!> SSYEV computes all eigenvalues and, optionally, eigenvectors of a symmetric matrix.
pure subroutine ssyev(jobz, uplo, n, a, lda, w, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DSYEV
!> See also: [[mfi_syev]], [[syev]].
!> DSYEV computes all eigenvalues and, optionally, eigenvectors of a symmetric matrix.
pure subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

