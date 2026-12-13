module f77_lapack_geequb
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEEQUB.
!> Supports s, d, c, z.
!> See also: [[mfi_geequb]], [[sgeequb]], [[dgeequb]], [[cgeequb]], [[zgeequb]].
interface f77_geequb
!> Original interface for SGEEQUB
!> See also: [[mfi_geequb]], [[geequb]].
!> SGEEQUB computes row and column scaling factors to equilibrate a
!> general matrix.
pure subroutine sgeequb(m, n, a, lda, r, c, rowcnd, colcnd, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(out) :: r(*)
    real(REAL32), intent(out) :: c(*)
    real(REAL32), intent(out) :: rowcnd
    real(REAL32), intent(out) :: colcnd
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGEEQUB
!> See also: [[mfi_geequb]], [[geequb]].
!> DGEEQUB computes row and column scaling factors to equilibrate a
!> general matrix.
pure subroutine dgeequb(m, n, a, lda, r, c, rowcnd, colcnd, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(out) :: r(*)
    real(REAL64), intent(out) :: c(*)
    real(REAL64), intent(out) :: rowcnd
    real(REAL64), intent(out) :: colcnd
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGEEQUB
!> See also: [[mfi_geequb]], [[geequb]].
!> CGEEQUB computes row and column scaling factors to equilibrate a
!> general matrix.
pure subroutine cgeequb(m, n, a, lda, r, c, rowcnd, colcnd, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(out) :: r(*)
    real(REAL32), intent(out) :: c(*)
    real(REAL32), intent(out) :: rowcnd
    real(REAL32), intent(out) :: colcnd
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGEEQUB
!> See also: [[mfi_geequb]], [[geequb]].
!> ZGEEQUB computes row and column scaling factors to equilibrate a
!> general matrix.
pure subroutine zgeequb(m, n, a, lda, r, c, rowcnd, colcnd, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(out) :: r(*)
    real(REAL64), intent(out) :: c(*)
    real(REAL64), intent(out) :: rowcnd
    real(REAL64), intent(out) :: colcnd
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

