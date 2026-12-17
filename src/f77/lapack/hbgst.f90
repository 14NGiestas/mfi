module f77_lapack_hbgst
    use iso_fortran_env
    implicit none

!> Generic old style interface for HBGST.
!> Supports c, z.
!> See also: [[mfi_hbgst]], [[chbgst]], [[zhbgst]].
interface f77_hbgst
!> Original interface for CHBGST
!> See also: [[mfi_hbgst]], [[hbgst]].
!> CHBGST reduces a symmetric/Hermitian positive-definite banded
!> generalized eigenproblem to standard form.
pure subroutine chbgst(vect, uplo, n, ka, kb, ab, ldab, bb, ldbb, x, ldx, &
                         work, &
                         rwork, info)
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
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(in) :: bb(ldbb,*)
    complex(REAL32), intent(out) :: x(ldx,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHBGST
!> See also: [[mfi_hbgst]], [[hbgst]].
!> ZHBGST reduces a symmetric/Hermitian positive-definite banded
!> generalized eigenproblem to standard form.
pure subroutine zhbgst(vect, uplo, n, ka, kb, ab, ldab, bb, ldbb, x, ldx, &
                         work, &
                         rwork, info)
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
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(in) :: bb(ldbb,*)
    complex(REAL64), intent(out) :: x(ldx,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

