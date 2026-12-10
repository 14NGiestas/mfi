module f77_lapack_orgqr
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORGQR.
!> Supports s, d.
!> See also: [[mfi_orgqr]], [[sorgqr]], [[dorgqr]].
interface f77_orgqr
!> Original interface for SORGQR
!> See also: [[mfi_orgqr]], [[orgqr]].
!> This routine generates an \(M \times N \) real(REAL32) matrix \( Q \).
!> It has orthonormal columns and is defined as the first \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:sgeqrf]].
pure subroutine sorgqr(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for DORGQR
!> See also: [[mfi_orgqr]], [[orgqr]].
!> This routine generates an \(M \times N \) real(REAL64) matrix \( Q \).
!> It has orthonormal columns and is defined as the first \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:dgeqrf]].
pure subroutine dorgqr(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
end module

