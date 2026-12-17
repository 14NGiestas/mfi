module f77_lapack_ungqr
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNGQR.
!> Supports c, z.
!> See also: [[mfi_ungqr]], [[cungqr]], [[zungqr]].
interface f77_ungqr
!> Original interface for CUNGQR
!> See also: [[mfi_ungqr]], [[ungqr]].
!> This routine generates an \(M \times N \) complex(REAL32) matrix \( Q \).
!> It has orthonormal columns and is defined as the first \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:cgeqrf]].
pure subroutine cungqr(m, n, k, a, lda, tau, work, lwork, info)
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
!> Original interface for ZUNGQR
!> See also: [[mfi_ungqr]], [[ungqr]].
!> This routine generates an \(M \times N \) complex(REAL64) matrix \( Q \).
!> It has orthonormal columns and is defined as the first \( N \) columns of
!> a product of \( K \) elementary reflectors of order \( M \):
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:zgeqrf]].
pure subroutine zungqr(m, n, k, a, lda, tau, work, lwork, info)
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

