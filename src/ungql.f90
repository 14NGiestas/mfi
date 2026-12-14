module f77_lapack_ungql
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNGQL.
!> Supports c, z.
!> See also: [[mfi_ungql]], [[cungql]], [[zungql]].
interface f77_ungql
!> Original interface for CUNGQL
!> See also: [[mfi_ungql]], [[ungql]].
!> This routine generates an \(M \times N \) complex(REAL32) matrix \( Q \).
!> It has orthonormal columns and is defined as the last \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> as returned by [[f77_geqlf:cgeqlf]].
pure subroutine cungql(m, n, k, a, lda, tau, work, lwork, info)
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
!> Original interface for ZUNGQL
!> See also: [[mfi_ungql]], [[ungql]].
!> This routine generates an \(M \times N \) complex(REAL64) matrix \( Q \).
!> It has orthonormal columns and is defined as the last \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(k) . . . H(2) H(1) \)
!> as returned by [[f77_geqlf:zgeqlf]].
pure subroutine zungql(m, n, k, a, lda, tau, work, lwork, info)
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

