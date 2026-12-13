module f77_lapack_hpev
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPEV.
!> Supports c, z.
!> See also: [[mfi_hpev]], [[chpev]], [[zhpev]].
interface f77_hpev
!> Original interface for CHPEV
!> See also: [[mfi_hpev]], [[hpev]].
!> CHPEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian packed matrix.
pure subroutine chpev(jobz, uplo, n, ap, w, z, ldz, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for ZHPEV
!> See also: [[mfi_hpev]], [[hpev]].
!> ZHPEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian packed matrix.
pure subroutine zhpev(jobz, uplo, n, ap, w, z, ldz, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
end interface
end module


!> Umbrella module - re-exports all per-routine interfaces
