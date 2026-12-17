module f77_lapack_stevx
    use iso_fortran_env
    implicit none

!> Generic old style interface for STEVX.
!> Supports s, d.
!> See also: [[mfi_stevx]], [[sstevx]], [[dstevx]].
interface f77_stevx
!> Original interface for SSTEVX
!> See also: [[mfi_stevx]], [[stevx]].
!> SSTEVX computes selected eigenvalues and, optionally,
!> eigenvectors of a real symmetric tridiagonal matrix.
pure subroutine sstevx(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, &
                         ldz, work, iwork, ifail, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: range
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSTEVX
!> See also: [[mfi_stevx]], [[stevx]].
!> DSTEVX computes selected eigenvalues and, optionally,
!> eigenvectors of a real symmetric tridiagonal matrix.
pure subroutine dstevx(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, &
                         ldz, work, iwork, ifail, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: range
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

