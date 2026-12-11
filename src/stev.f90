module f77_lapack_stev
    use iso_fortran_env
    implicit none

!> Generic old style interface for STEV.
!> Supports s, d.
!> See also: [[mfi_stev]], [[sstev]], [[dstev]].
interface f77_stev
!> Original interface for SSTEV
!> See also: [[mfi_stev]], [[stev]].
!> SSTEV computes all eigenvalues and, optionally, eigenvectors
!> of a real symmetric tridiagonal matrix.
pure subroutine sstev(jobz, n, d, e, z, ldz, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for DSTEV
!> See also: [[mfi_stev]], [[stev]].
!> DSTEV computes all eigenvalues and, optionally, eigenvectors
!> of a real symmetric tridiagonal matrix.
pure subroutine dstev(jobz, n, d, e, z, ldz, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
end interface
end module

