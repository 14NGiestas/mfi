module f77_lapack_sbgst
    use iso_fortran_env
    implicit none

!> Generic old style interface for SBGST.
!> Supports s, d.
!> See also: [[mfi_sbgst]], [[ssbgst]], [[dsbgst]].
interface f77_sbgst
!> Original interface for SSBGST
!> See also: [[mfi_sbgst]], [[sbgst]].
!> SSBGST reduces a symmetric/Hermitian positive-definite banded
!> generalized eigenproblem to standard form.
pure subroutine ssbgst(vect, uplo, n, ka, kb, ab, ldab, bb, ldbb, x, ldx, &
                         work, &
                         info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: vect
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldx
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(in) :: bb(ldbb,*)
    real(REAL32), intent(out) :: x(ldx,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSBGST
!> See also: [[mfi_sbgst]], [[sbgst]].
!> DSBGST reduces a symmetric/Hermitian positive-definite banded
!> generalized eigenproblem to standard form.
pure subroutine dsbgst(vect, uplo, n, ka, kb, ab, ldab, bb, ldbb, x, ldx, &
                         work, &
                         info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: vect
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldx
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(in) :: bb(ldbb,*)
    real(REAL64), intent(out) :: x(ldx,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

