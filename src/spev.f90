module f77_lapack_spev
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPEV.
!> Supports s, d.
!> See also: [[mfi_spev]], [[sspev]], [[dspev]].
interface f77_spev
!> Original interface for SSPEV
!> See also: [[mfi_spev]], [[spev]].
!> SSPEV computes all eigenvalues and, optionally, eigenvectors of a symmetric packed matrix.
pure subroutine sspev(jobz, uplo, n, ap, w, z, ldz, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for DSPEV
!> See also: [[mfi_spev]], [[spev]].
!> DSPEV computes all eigenvalues and, optionally, eigenvectors of a symmetric packed matrix.
pure subroutine dspev(jobz, uplo, n, ap, w, z, ldz, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
end interface
end module

