module f77_lapack_heev
    use iso_fortran_env
    implicit none

!> Generic old style interface for HEEV.
!> Supports c, z.
!> See also: [[mfi_heev]], [[cheev]], [[zheev]].
interface f77_heev
!> Original interface for CHEEV
!> See also: [[mfi_heev]], [[heev]].
!> CHEEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian matrix.
pure subroutine cheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZHEEV
!> See also: [[mfi_heev]], [[heev]].
!> ZHEEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian matrix.
pure subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

