module f77_lapack_orgrq
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORGRQ.
!> Supports s, d.
!> See also: [[mfi_orgrq]], [[sorgrq]], [[dorgrq]].
interface f77_orgrq
!> Original interface for SORGRQ
!> See also: [[mfi_orgrq]], [[orgrq]].
!> This routine generates an \(M \times N \) real(REAL32) matrix \( Q \).
!> It has orthonormal rows and is defined as the last \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(1)^\dagger H(2)^\dagger . . . H(k)^\dagger \)
!> as returned by [[f77_gerqf:sgerqf]].
pure subroutine sorgrq(m, n, k, a, lda, tau, work, lwork, info)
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
!> Original interface for DORGRQ
!> See also: [[mfi_orgrq]], [[orgrq]].
!> This routine generates an \(M \times N \) real(REAL64) matrix \( Q \).
!> It has orthonormal rows and is defined as the last \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(1)^\dagger H(2)^\dagger . . . H(k)^\dagger \)
!> as returned by [[f77_gerqf:dgerqf]].
pure subroutine dorgrq(m, n, k, a, lda, tau, work, lwork, info)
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

