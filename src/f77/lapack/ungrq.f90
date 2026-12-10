module f77_lapack_ungrq
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNGRQ.
!> Supports c, z.
!> See also: [[mfi_ungrq]], [[cungrq]], [[zungrq]].
interface f77_ungrq
!> Original interface for CUNGRQ
!> See also: [[mfi_ungrq]], [[ungrq]].
!> This routine generates an \(M \times N \) complex(REAL32) matrix \( Q \).
!> It has orthonormal rows and is defined as the last \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(1)^\dagger H(2)^\dagger . . . H(k)^\dagger \)
!> as returned by [[f77_gerqf:cgerqf]].
pure subroutine cungrq(m, n, k, a, lda, tau, work, lwork, info)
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
!> Original interface for ZUNGRQ
!> See also: [[mfi_ungrq]], [[ungrq]].
!> This routine generates an \(M \times N \) complex(REAL64) matrix \( Q \).
!> It has orthonormal rows and is defined as the last \( M \) rows of
!> a product of \( K \) elementary reflectors of order \( N \):
!> \( Q  =  H(1)^\dagger H(2)^\dagger . . . H(k)^\dagger \)
!> as returned by [[f77_gerqf:zgerqf]].
pure subroutine zungrq(m, n, k, a, lda, tau, work, lwork, info)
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

