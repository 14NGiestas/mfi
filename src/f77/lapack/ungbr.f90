module f77_lapack_ungbr
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNGBR.
!> Supports c, z.
!> See also: [[mfi_ungbr]], [[cungbr]], [[zungbr]].
interface f77_ungbr
!> Original interface for CUNGBR
!> See also: [[mfi_ungbr]], [[ungbr]].
!> CUNGBR generates one of the real orthogonal / complex unitary
!> matrices Q or P from the bidiagonal reduction ?gebrd.
pure subroutine cungbr(vect, m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: vect
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZUNGBR
!> See also: [[mfi_ungbr]], [[ungbr]].
!> ZUNGBR generates one of the real orthogonal / complex unitary
!> matrices Q or P from the bidiagonal reduction ?gebrd.
pure subroutine zungbr(vect, m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: vect
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

