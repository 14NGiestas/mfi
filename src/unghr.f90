module f77_lapack_unghr
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNGHR.
!> Supports c, z.
!> See also: [[mfi_unghr]], [[cunghr]], [[zunghr]].
interface f77_unghr
!> Original interface for CUNGHR
!> See also: [[mfi_unghr]], [[unghr]].
!> CUNGHR generates the orthogonal/unitary matrix Q from the
!> Hessenberg reduction ?gehrd.
pure subroutine cunghr(n, ilo, ihi, a, lda, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZUNGHR
!> See also: [[mfi_unghr]], [[unghr]].
!> ZUNGHR generates the orthogonal/unitary matrix Q from the
!> Hessenberg reduction ?gehrd.
pure subroutine zunghr(n, ilo, ihi, a, lda, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

