module f77_lapack_stevr
    use iso_fortran_env
    implicit none

!> Generic old style interface for STEVR.
!> Supports s, d.
!> See also: [[mfi_stevr]], [[sstevr]], [[dstevr]].
interface f77_stevr
!> Original interface for SSTEVR
!> See also: [[mfi_stevr]], [[stevr]].
!> SSTEVR computes selected eigenvalues and, optionally,
!> eigenvectors of a real symmetric tridiagonal matrix (MRRR algorithm).
pure subroutine sstevr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, &
                         ldz, isuppz, work, lwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: range
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: isuppz(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSTEVR
!> See also: [[mfi_stevr]], [[stevr]].
!> DSTEVR computes selected eigenvalues and, optionally,
!> eigenvectors of a real symmetric tridiagonal matrix (MRRR algorithm).
pure subroutine dstevr(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, &
                         ldz, isuppz, work, lwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: range
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: isuppz(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

