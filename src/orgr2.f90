module f77_lapack_orgr2
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORGR2.
!> Supports s, d.
!> See also: [[mfi_orgr2]], [[sorgr2]], [[dorgr2]].
interface f77_orgr2
!> Original interface for SORGR2
!> See also: [[mfi_orgr2]], [[orgr2]].
!> This routine generates an \(M \times N \) real(REAL32)
!> matrix \( Q \) with orthonormal rows,
!> which is defined as the last \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \).
!> \( Q  =  H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:sgerqf]].
pure subroutine sorgr2(m, n, k, a, lda, tau, work, info)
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
!> Original interface for DORGR2
!> See also: [[mfi_orgr2]], [[orgr2]].
!> This routine generates an \(M \times N \) real(REAL64)
!> matrix \( Q \) with orthonormal rows,
!> which is defined as the last \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \).
!> \( Q  =  H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:dgerqf]].
pure subroutine dorgr2(m, n, k, a, lda, tau, work, info)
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

