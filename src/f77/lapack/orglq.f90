module f77_lapack_orglq
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORGLQ.
!> Supports s, d.
!> See also: [[mfi_orglq]], [[sorglq]], [[dorglq]].
interface f77_orglq
!> Original interface for SORGLQ
!> See also: [[mfi_orglq]], [[orglq]].
!> This routine generates an \(M \times N \) real(REAL32) matrix \( Q \).
!> It has orthonormal rows and is defined as the first \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(k)^\dagger . . . H(2)^\dagger H(1)^\dagger \)
!> as returned by [[f77_gelqf:sgelqf]].
pure subroutine sorglq(m, n, k, a, lda, tau, work, lwork, info)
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
!> Original interface for DORGLQ
!> See also: [[mfi_orglq]], [[orglq]].
!> This routine generates an \(M \times N \) real(REAL64) matrix \( Q \).
!> It has orthonormal rows and is defined as the first \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(k)^\dagger . . . H(2)^\dagger H(1)^\dagger \)
!> as returned by [[f77_gelqf:dgelqf]].
pure subroutine dorglq(m, n, k, a, lda, tau, work, lwork, info)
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

