module f77_lapack_ungtr
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNGTR.
!> Supports c, z.
!> See also: [[mfi_ungtr]], [[cungtr]], [[zungtr]].
interface f77_ungtr
!> Original interface for CUNGTR
!> See also: [[mfi_ungtr]], [[ungtr]].
!> CUNGTR generates the orthogonal/unitary matrix Q from the
!> tridiagonal reduction ?sytrd/?hetrd.
pure subroutine cungtr(uplo, n, a, lda, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZUNGTR
!> See also: [[mfi_ungtr]], [[ungtr]].
!> ZUNGTR generates the orthogonal/unitary matrix Q from the
!> tridiagonal reduction ?sytrd/?hetrd.
pure subroutine zungtr(uplo, n, a, lda, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

