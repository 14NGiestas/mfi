module f77_lapack_laqge
    use iso_fortran_env
    implicit none

!> Generic old style interface for LAQGE.
!> Supports s, d, c, z.
!> See also: [[mfi_laqge]], [[slaqge]], [[dlaqge]], [[claqge]], [[zlaqge]].
interface f77_laqge
!> Original interface for SLAQGE
!> See also: [[mfi_laqge]], [[laqge]].
!> SLAQGE equilibrates a general M by N matrix using row and
!> column scaling factors.
pure subroutine slaqge(m, n, a, lda, r, c, rowcnd, colcnd, amax, equed)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(in) :: r(*)
    real(REAL32), intent(in) :: c(*)
    real(REAL32), intent(in) :: rowcnd
    real(REAL32), intent(in) :: colcnd
    real(REAL32), intent(in) :: amax
    character, intent(out) :: equed
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DLAQGE
!> See also: [[mfi_laqge]], [[laqge]].
!> DLAQGE equilibrates a general M by N matrix using row and
!> column scaling factors.
pure subroutine dlaqge(m, n, a, lda, r, c, rowcnd, colcnd, amax, equed)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(in) :: r(*)
    real(REAL64), intent(in) :: c(*)
    real(REAL64), intent(in) :: rowcnd
    real(REAL64), intent(in) :: colcnd
    real(REAL64), intent(in) :: amax
    character, intent(out) :: equed
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CLAQGE
!> See also: [[mfi_laqge]], [[laqge]].
!> CLAQGE equilibrates a general M by N matrix using row and
!> column scaling factors.
pure subroutine claqge(m, n, a, lda, r, c, rowcnd, colcnd, amax, equed)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(in) :: r(*)
    real(REAL32), intent(in) :: c(*)
    real(REAL32), intent(in) :: rowcnd
    real(REAL32), intent(in) :: colcnd
    real(REAL32), intent(in) :: amax
    character, intent(out) :: equed
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZLAQGE
!> See also: [[mfi_laqge]], [[laqge]].
!> ZLAQGE equilibrates a general M by N matrix using row and
!> column scaling factors.
pure subroutine zlaqge(m, n, a, lda, r, c, rowcnd, colcnd, amax, equed)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(in) :: r(*)
    real(REAL64), intent(in) :: c(*)
    real(REAL64), intent(in) :: rowcnd
    real(REAL64), intent(in) :: colcnd
    real(REAL64), intent(in) :: amax
    character, intent(out) :: equed
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

