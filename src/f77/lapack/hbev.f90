module f77_lapack_hbev
    use iso_fortran_env
    implicit none

!> Generic old style interface for HBEV.
!> Supports c, z.
!> See also: [[mfi_hbev]], [[chbev]], [[zhbev]].
interface f77_hbev
!> Original interface for CHBEV
!> See also: [[mfi_hbev]], [[hbev]].
!> CHBEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian band matrix.
pure subroutine chbev(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
end subroutine
!> Original interface for ZHBEV
!> See also: [[mfi_hbev]], [[hbev]].
!> ZHBEV computes all eigenvalues and, optionally, eigenvectors of a Hermitian band matrix.
pure subroutine zhbev(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
end subroutine
end interface
end module

