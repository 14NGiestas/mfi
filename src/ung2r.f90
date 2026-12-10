module f77_lapack_ung2r
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNG2R.
!> Supports c, z.
!> See also: [[mfi_ung2r]], [[cung2r]], [[zung2r]].
interface f77_ung2r
!> Original interface for CUNG2R
!> See also: [[mfi_ung2r]], [[ung2r]].
!> This routine generates an \(M \times N \) complex(REAL32)
!> matrix \( Q \) with orthonormal columns,
!> which is defined as the first \( N \) columns of a product of \( K \) elementary
!> reflectors of order \( M \).
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:cgeqrf]].
pure subroutine cung2r(m, n, k, a, lda, tau, work, info)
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
!> Original interface for ZUNG2R
!> See also: [[mfi_ung2r]], [[ung2r]].
!> This routine generates an \(M \times N \) complex(REAL64)
!> matrix \( Q \) with orthonormal columns,
!> which is defined as the first \( N \) columns of a product of \( K \) elementary
!> reflectors of order \( M \).
!> \( Q  =  H(1) H(2) . . . H(k) \)
!> as returned by [[f77_geqrf:zgeqrf]].
pure subroutine zung2r(m, n, k, a, lda, tau, work, info)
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

