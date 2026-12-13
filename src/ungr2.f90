module f77_lapack_ungr2
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNGR2.
!> Supports c, z.
!> See also: [[mfi_ungr2]], [[cungr2]], [[zungr2]].
interface f77_ungr2
!> Original interface for CUNGR2
!> See also: [[mfi_ungr2]], [[ungr2]].
!> This routine generates an \(M \times N \) complex(REAL32)
!> matrix \( Q \) with orthonormal rows,
!> which is defined as the last \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \).
!> \( Q  =  H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:cgerqf]].
pure subroutine cungr2(m, n, k, a, lda, tau, work, info)
    import :: REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
!> Original interface for ZUNGR2
!> See also: [[mfi_ungr2]], [[ungr2]].
!> This routine generates an \(M \times N \) complex(REAL64)
!> matrix \( Q \) with orthonormal rows,
!> which is defined as the last \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \).
!> \( Q  =  H(1)^\dagger H(2)^\dagger \cdots H(k)^\dagger \)
!> as returned by [[f77_gerqf:zgerqf]].
pure subroutine zungr2(m, n, k, a, lda, tau, work, info)
    import :: REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(out) :: info
end subroutine
end interface
end module

