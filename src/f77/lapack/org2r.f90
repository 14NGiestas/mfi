module f77_lapack_org2r
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORG2R.
!> Supports s, d.
!> See also: [[mfi_org2r]], [[sorg2r]], [[dorg2r]].
interface f77_org2r
!> Original interface for SORG2R
!> See also: [[mfi_org2r]], [[org2r]].
!> This routine generates an \(M \times N \) real(REAL32)
!> matrix \( Q \) with orthonormal columns,
!> which is defined as the first \( N \) columns of a product of \( K \) elementary
!> reflectors of order \( M \).
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:sgeqrf]].
pure subroutine sorg2r(m, n, k, a, lda, tau, work, info)
    import :: REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for DORG2R
!> See also: [[mfi_org2r]], [[org2r]].
!> This routine generates an \(M \times N \) real(REAL64)
!> matrix \( Q \) with orthonormal columns,
!> which is defined as the first \( N \) columns of a product of \( K \) elementary
!> reflectors of order \( M \).
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:dgeqrf]].
pure subroutine dorg2r(m, n, k, a, lda, tau, work, info)
    import :: REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
end module

