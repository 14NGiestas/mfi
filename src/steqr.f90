module f77_lapack_steqr
    use iso_fortran_env
    implicit none

!> Generic old style interface for STEQR.
!> Supports s, d, c, z.
!> See also: [[mfi_steqr]], [[ssteqr]], [[dsteqr]], [[csteqr]], [[zsteqr]].
interface f77_steqr
!> Original interface for SSTEQR
!> See also: [[mfi_steqr]], [[steqr]].
!> SSTEQR computes all eigenvalues and, optionally, eigenvectors of
!> a symmetric/Hermitian tridiagonal matrix using the implicit QL/QR
!> algorithm.
pure subroutine ssteqr(compz, n, d, e, z, ldz, work, info)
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
!> Original interface for DSTEQR
!> See also: [[mfi_steqr]], [[steqr]].
!> DSTEQR computes all eigenvalues and, optionally, eigenvectors of
!> a symmetric/Hermitian tridiagonal matrix using the implicit QL/QR
!> algorithm.
pure subroutine dsteqr(compz, n, d, e, z, ldz, work, info)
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
!> Original interface for CSTEQR
!> See also: [[mfi_steqr]], [[steqr]].
!> CSTEQR computes all eigenvalues and, optionally, eigenvectors of
!> a symmetric/Hermitian tridiagonal matrix using the implicit QL/QR
!> algorithm.
pure subroutine csteqr(compz, n, d, e, z, ldz, work, info)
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
!> Original interface for ZSTEQR
!> See also: [[mfi_steqr]], [[steqr]].
!> ZSTEQR computes all eigenvalues and, optionally, eigenvectors of
!> a symmetric/Hermitian tridiagonal matrix using the implicit QL/QR
!> algorithm.
pure subroutine zsteqr(compz, n, d, e, z, ldz, work, info)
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

