module f77_lapack_gesc2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GESC2.
!> Supports s, d, c, z.
!> See also: [[mfi_gesc2]], [[sgesc2]], [[dgesc2]], [[cgesc2]], [[zgesc2]].
interface f77_gesc2
!> Original interface for SGESC2
!> See also: [[mfi_gesc2]], [[gesc2]].
!> SGESC2 solves a linear system using the LU factors with
!> complete pivoting, with scaling.
pure subroutine sgesc2(n, a, lda, rhs, ipiv, jpiv, scale)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(inout) :: rhs(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(in) :: jpiv(*)
    real(REAL32), intent(out) :: scale
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGESC2
!> See also: [[mfi_gesc2]], [[gesc2]].
!> DGESC2 solves a linear system using the LU factors with
!> complete pivoting, with scaling.
pure subroutine dgesc2(n, a, lda, rhs, ipiv, jpiv, scale)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(inout) :: rhs(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(in) :: jpiv(*)
    real(REAL64), intent(out) :: scale
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGESC2
!> See also: [[mfi_gesc2]], [[gesc2]].
!> CGESC2 solves a linear system using the LU factors with
!> complete pivoting, with scaling.
pure subroutine cgesc2(n, a, lda, rhs, ipiv, jpiv, scale)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(inout) :: rhs(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(in) :: jpiv(*)
    real(REAL32), intent(out) :: scale
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGESC2
!> See also: [[mfi_gesc2]], [[gesc2]].
!> ZGESC2 solves a linear system using the LU factors with
!> complete pivoting, with scaling.
pure subroutine zgesc2(n, a, lda, rhs, ipiv, jpiv, scale)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(inout) :: rhs(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(in) :: jpiv(*)
    real(REAL64), intent(out) :: scale
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

