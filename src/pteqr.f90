module f77_lapack_pteqr
    use iso_fortran_env
    implicit none

!> Generic old style interface for PTEQR.
!> Supports s, d, c, z.
!> See also: [[mfi_pteqr]], [[spteqr]], [[dpteqr]], [[cpteqr]], [[zpteqr]].
interface f77_pteqr
!> Original interface for SPTEQR
!> See also: [[mfi_pteqr]], [[pteqr]].
!> SPTEQR computes all eigenvalues and, optionally, eigenvectors of
!> a positive definite tridiagonal matrix. D, E and WORK are real for all
!> types (only Z is complex for c/z).
pure subroutine spteqr(compz, n, d, e, z, ldz, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: compz
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(inout) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for DPTEQR
!> See also: [[mfi_pteqr]], [[pteqr]].
!> DPTEQR computes all eigenvalues and, optionally, eigenvectors of
!> a positive definite tridiagonal matrix. D, E and WORK are real for all
!> types (only Z is complex for c/z).
pure subroutine dpteqr(compz, n, d, e, z, ldz, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: compz
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(inout) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for CPTEQR
!> See also: [[mfi_pteqr]], [[pteqr]].
!> CPTEQR computes all eigenvalues and, optionally, eigenvectors of
!> a positive definite tridiagonal matrix. D, E and WORK are real for all
!> types (only Z is complex for c/z).
pure subroutine cpteqr(compz, n, d, e, z, ldz, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: compz
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(inout) :: e(*)
    complex(REAL32), intent(inout) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for ZPTEQR
!> See also: [[mfi_pteqr]], [[pteqr]].
!> ZPTEQR computes all eigenvalues and, optionally, eigenvectors of
!> a positive definite tridiagonal matrix. D, E and WORK are real for all
!> types (only Z is complex for c/z).
pure subroutine zpteqr(compz, n, d, e, z, ldz, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: compz
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(inout) :: e(*)
    complex(REAL64), intent(inout) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
end interface
end module

