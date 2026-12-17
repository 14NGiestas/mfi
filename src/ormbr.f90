module f77_lapack_ormbr
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORMBR.
!> Supports s, d.
!> See also: [[mfi_ormbr]], [[sormbr]], [[dormbr]].
interface f77_ormbr
!> Original interface for SORMBR
!> See also: [[mfi_ormbr]], [[ormbr]].
!> SORMBR multiplies a matrix by Q or P from the bidiagonal
!> reduction ?gebrd.
pure subroutine sormbr(vect, side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: vect
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: tau(*)
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DORMBR
!> See also: [[mfi_ormbr]], [[ormbr]].
!> DORMBR multiplies a matrix by Q or P from the bidiagonal
!> reduction ?gebrd.
pure subroutine dormbr(vect, side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: vect
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: tau(*)
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
end interface
end module

