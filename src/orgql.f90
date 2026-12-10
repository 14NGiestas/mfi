module f77_lapack_orgql
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORGQL.
!> Supports s, d.
!> See also: [[mfi_orgql]], [[sorgql]], [[dorgql]].
interface f77_orgql
!> Original interface for SORGQL
!> See also: [[mfi_orgql]], [[orgql]].
!> This routine generates an \(M \times N \) real(REAL32) matrix \( Q \).
!> It has orthonormal columns and is defined as the last \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> as returned by [[f77_geqlf:sgeqlf]].
pure subroutine sorgql(m, n, k, a, lda, tau, work, lwork, info)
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
!> Original interface for DORGQL
!> See also: [[mfi_orgql]], [[orgql]].
!> This routine generates an \(M \times N \) real(REAL64) matrix \( Q \).
!> It has orthonormal columns and is defined as the last \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> as returned by [[f77_geqlf:dgeqlf]].
pure subroutine dorgql(m, n, k, a, lda, tau, work, lwork, info)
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

