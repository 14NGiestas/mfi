module f77_lapack_stedc
    use iso_fortran_env
    implicit none

!> Generic old style interface for STEDC.
!> Supports s, d, c, z.
!> See also: [[mfi_stedc]], [[sstedc]], [[dstedc]], [[cstedc]], [[zstedc]].
interface f77_stedc
!> Original interface for SSTEDC
!> See also: [[mfi_stedc]], [[stedc]].
!> SSTEDC computes all eigenvalues and, optionally, eigenvectors of
!> a symmetric/Hermitian tridiagonal matrix using divide and conquer. D and
!> E are real for all types; WORK is real for s/d and complex for c/z;
!> RWORK is real.
pure subroutine sstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: compz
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
!> Original interface for DSTEDC
!> See also: [[mfi_stedc]], [[stedc]].
!> DSTEDC computes all eigenvalues and, optionally, eigenvectors of
!> a symmetric/Hermitian tridiagonal matrix using divide and conquer. D and
!> E are real for all types; WORK is real for s/d and complex for c/z;
!> RWORK is real.
pure subroutine dstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: compz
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
!> Original interface for CSTEDC
!> See also: [[mfi_stedc]], [[stedc]].
!> CSTEDC computes all eigenvalues and, optionally, eigenvectors of
!> a symmetric/Hermitian tridiagonal matrix using divide and conquer. D and
!> E are real for all types; WORK is real for s/d and complex for c/z;
!> RWORK is real.
pure subroutine cstedc(compz, n, d, e, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: compz
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: rwork(*)
    complex(REAL32), intent(inout) :: z(ldz,*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    integer, intent(in) :: lrwork
end subroutine
!> Original interface for ZSTEDC
!> See also: [[mfi_stedc]], [[stedc]].
!> ZSTEDC computes all eigenvalues and, optionally, eigenvectors of
!> a symmetric/Hermitian tridiagonal matrix using divide and conquer. D and
!> E are real for all types; WORK is real for s/d and complex for c/z;
!> RWORK is real.
pure subroutine zstedc(compz, n, d, e, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: compz
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: rwork(*)
    complex(REAL64), intent(inout) :: z(ldz,*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    integer, intent(in) :: lrwork
end subroutine
end interface
end module

