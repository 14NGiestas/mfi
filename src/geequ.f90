module f77_lapack_geequ
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEEQU.
!> Supports s, d, c, z.
!> See also: [[mfi_geequ]], [[sgeequ]], [[dgeequ]], [[cgeequ]], [[zgeequ]].
interface f77_geequ
!> Original interface for SGEEQU
!> See also: [[mfi_geequ]], [[geequ]].
!> SGEEQU computes row and column scaling factors to equilibrate a
!> general matrix.
pure subroutine sgeequ(m, n, a, lda, r, c, rowcnd, colcnd, amax, info)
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
!> Original interface for DGEEQU
!> See also: [[mfi_geequ]], [[geequ]].
!> DGEEQU computes row and column scaling factors to equilibrate a
!> general matrix.
pure subroutine dgeequ(m, n, a, lda, r, c, rowcnd, colcnd, amax, info)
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
!> Original interface for CGEEQU
!> See also: [[mfi_geequ]], [[geequ]].
!> CGEEQU computes row and column scaling factors to equilibrate a
!> general matrix.
pure subroutine cgeequ(m, n, a, lda, r, c, rowcnd, colcnd, amax, info)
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
!> Original interface for ZGEEQU
!> See also: [[mfi_geequ]], [[geequ]].
!> ZGEEQU computes row and column scaling factors to equilibrate a
!> general matrix.
pure subroutine zgeequ(m, n, a, lda, r, c, rowcnd, colcnd, amax, info)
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

