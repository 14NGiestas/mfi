module f77_lapack_ungl2
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNGL2.
!> Supports c, z.
!> See also: [[mfi_ungl2]], [[cungl2]], [[zungl2]].
interface f77_ungl2
!> Original interface for CUNGL2
!> See also: [[mfi_ungl2]], [[ungl2]].
!> It is defined as the first \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \), as returned by gelqf.
pure subroutine cungl2(m, n, k, a, lda, tau, work, info)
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
!> Original interface for ZUNGL2
!> See also: [[mfi_ungl2]], [[ungl2]].
!> It is defined as the first \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \), as returned by gelqf.
pure subroutine zungl2(m, n, k, a, lda, tau, work, info)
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

