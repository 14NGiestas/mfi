module f77_lapack_hpevd
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPEVD.
!> Supports c, z.
!> See also: [[mfi_hpevd]], [[chpevd]], [[zhpevd]].
interface f77_hpevd
!> Original interface for CHPEVD
!> See also: [[mfi_hpevd]], [[hpevd]].
!> CHPEVD computes all eigenvalues and, optionally, eigenvectors
!> of a symmetric (or Hermitian) matrix in packed storage using divide and
!> conquer.
pure subroutine chpevd(jobz, uplo, n, ap, w, z, ldz, work, lwork, &
                         rwork, lrwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    complex(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(in) :: lrwork
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHPEVD
!> See also: [[mfi_hpevd]], [[hpevd]].
!> ZHPEVD computes all eigenvalues and, optionally, eigenvectors
!> of a symmetric (or Hermitian) matrix in packed storage using divide and
!> conquer.
pure subroutine zhpevd(jobz, uplo, n, ap, w, z, ldz, work, lwork, &
                         rwork, lrwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    complex(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(out) :: w(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(in) :: lrwork
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

