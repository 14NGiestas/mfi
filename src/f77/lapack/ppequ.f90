module f77_lapack_ppequ
    use iso_fortran_env
    implicit none

!> Generic old style interface for PPEQU.
!> Supports s, d, c, z.
!> See also: [[mfi_ppequ]], [[sppequ]], [[dppequ]], [[cppequ]], [[zppequ]].
interface f77_ppequ
!> Original interface for SPPEQU
!> See also: [[mfi_ppequ]], [[ppequ]].
!> SPPEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite matrix in packed storage.
pure subroutine sppequ(uplo, n, ap, s, scond, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: scond
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DPPEQU
!> See also: [[mfi_ppequ]], [[ppequ]].
!> DPPEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite matrix in packed storage.
pure subroutine dppequ(uplo, n, ap, s, scond, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: scond
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CPPEQU
!> See also: [[mfi_ppequ]], [[ppequ]].
!> CPPEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite matrix in packed storage.
pure subroutine cppequ(uplo, n, ap, s, scond, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: scond
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZPPEQU
!> See also: [[mfi_ppequ]], [[ppequ]].
!> ZPPEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite matrix in packed storage.
pure subroutine zppequ(uplo, n, ap, s, scond, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: scond
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

