module f77_lapack_unglq
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNGLQ.
!> Supports c, z.
!> See also: [[mfi_unglq]], [[cunglq]], [[zunglq]].
interface f77_unglq
!> Original interface for CUNGLQ
!> See also: [[mfi_unglq]], [[unglq]].
!> This routine generates an \(M \times N \) complex(REAL32) matrix \( Q \).
!> It has orthonormal rows and is defined as the first \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(k)^\dagger . . . H(2)^\dagger H(1)^\dagger \)
!> as returned by [[f77_gelqf:cgelqf]].
pure subroutine cunglq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNGLQ
!> See also: [[mfi_unglq]], [[unglq]].
!> This routine generates an \(M \times N \) complex(REAL64) matrix \( Q \).
!> It has orthonormal rows and is defined as the first \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(k)^\dagger . . . H(2)^\dagger H(1)^\dagger \)
!> as returned by [[f77_gelqf:zgelqf]].
pure subroutine zunglq(m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    integer, intent(out) :: info
end subroutine
end interface
end module

