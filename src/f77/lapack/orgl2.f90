module f77_lapack_orgl2
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORGL2.
!> Supports s, d.
!> See also: [[mfi_orgl2]], [[sorgl2]], [[dorgl2]].
interface f77_orgl2
!> Original interface for SORGL2
!> See also: [[mfi_orgl2]], [[orgl2]].
!> It is defined as the first \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \), as returned by gelqf.
pure subroutine sorgl2(m, n, k, a, lda, tau, work, info)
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
!> Original interface for DORGL2
!> See also: [[mfi_orgl2]], [[orgl2]].
!> It is defined as the first \( M \) rows of a product of \( K \) elementary
!> reflectors of order \( N \), as returned by gelqf.
pure subroutine dorgl2(m, n, k, a, lda, tau, work, info)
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

