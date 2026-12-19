module f77_lapack_poequ
    use iso_fortran_env
    implicit none

!> Generic old style interface for POEQU.
!> Supports s, d, c, z.
!> See also: [[mfi_poequ]], [[spoequ]], [[dpoequ]], [[cpoequ]], [[zpoequ]].
interface f77_poequ
!> Original interface for SPOEQU
!> See also: [[mfi_poequ]], [[poequ]].
!> SPOEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite matrix.
pure subroutine spoequ(n, a, lda, s, scond, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: scond
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DPOEQU
!> See also: [[mfi_poequ]], [[poequ]].
!> DPOEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite matrix.
pure subroutine dpoequ(n, a, lda, s, scond, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: scond
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CPOEQU
!> See also: [[mfi_poequ]], [[poequ]].
!> CPOEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite matrix.
pure subroutine cpoequ(n, a, lda, s, scond, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: scond
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZPOEQU
!> See also: [[mfi_poequ]], [[poequ]].
!> ZPOEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite matrix.
pure subroutine zpoequ(n, a, lda, s, scond, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: scond
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

