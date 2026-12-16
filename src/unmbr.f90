module f77_lapack_unmbr
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNMBR.
!> Supports c, z.
!> See also: [[mfi_unmbr]], [[cunmbr]], [[zunmbr]].
interface f77_unmbr
!> Original interface for CUNMBR
!> See also: [[mfi_unmbr]], [[unmbr]].
!> CUNMBR multiplies a matrix by Q or P from the bidiagonal
!> reduction ?gebrd.
pure subroutine cunmbr(vect, side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: vect
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: tau(*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZUNMBR
!> See also: [[mfi_unmbr]], [[unmbr]].
!> ZUNMBR multiplies a matrix by Q or P from the bidiagonal
!> reduction ?gebrd.
pure subroutine zunmbr(vect, side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: vect
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: tau(*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(inout) :: work(*)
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

