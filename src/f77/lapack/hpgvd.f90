module f77_lapack_hpgvd
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPGVD.
!> Supports c, z.
!> See also: [[mfi_hpgvd]], [[chpgvd]], [[zhpgvd]].
interface f77_hpgvd
!> Original interface for CHPGVD
!> See also: [[mfi_hpgvd]], [[hpgvd]].
!> CHPGVD computes all eigenvalues and, optionally, eigenvectors
!> of a generalized symmetric/Hermitian-definite eigenproblem, with both
!> matrices in packed storage, using divide and conquer.
pure subroutine chpgvd(itype, jobz, uplo, n, ap, bp, w, z, ldz, work, lwork, &
                         rwork, lrwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: bp(*)
    real(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(in) :: lrwork
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHPGVD
!> See also: [[mfi_hpgvd]], [[hpgvd]].
!> ZHPGVD computes all eigenvalues and, optionally, eigenvectors
!> of a generalized symmetric/Hermitian-definite eigenproblem, with both
!> matrices in packed storage, using divide and conquer.
pure subroutine zhpgvd(itype, jobz, uplo, n, ap, bp, w, z, ldz, work, lwork, &
                         rwork, lrwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: bp(*)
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

