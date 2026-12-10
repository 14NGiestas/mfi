module f77_lapack_sbev
    use iso_fortran_env
    implicit none

!> Generic old style interface for SBEV.
!> Supports s, d.
!> See also: [[mfi_sbev]], [[ssbev]], [[dsbev]].
interface f77_sbev
!> Original interface for SSBEV
!> See also: [[mfi_sbev]], [[sbev]].
!> SSBEV computes all eigenvalues and, optionally, eigenvectors of a symmetric band matrix.
pure subroutine ssbev(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
end subroutine
!> Original interface for DSBEV
!> See also: [[mfi_sbev]], [[sbev]].
!> DSBEV computes all eigenvalues and, optionally, eigenvectors of a symmetric band matrix.
pure subroutine dsbev(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
end subroutine
end interface
end module

