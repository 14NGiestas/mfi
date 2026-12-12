module f77_lapack_stevd
    use iso_fortran_env
    implicit none

!> Generic old style interface for STEVD.
!> Supports s, d.
!> See also: [[mfi_stevd]], [[sstevd]], [[dstevd]].
interface f77_stevd
!> Original interface for SSTEVD
!> See also: [[mfi_stevd]], [[stevd]].
!> SSTEVD computes all eigenvalues and, optionally, eigenvectors of
!> a real symmetric tridiagonal matrix. If eigenvectors are desired it uses
!> a divide and conquer algorithm.
pure subroutine sstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: z(ldz,*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
end subroutine
!> Original interface for DSTEVD
!> See also: [[mfi_stevd]], [[stevd]].
!> DSTEVD computes all eigenvalues and, optionally, eigenvectors of
!> a real symmetric tridiagonal matrix. If eigenvectors are desired it uses
!> a divide and conquer algorithm.
pure subroutine dstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: z(ldz,*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
end subroutine
end interface
end module

