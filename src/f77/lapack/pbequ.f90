module f77_lapack_pbequ
    use iso_fortran_env
    implicit none

!> Generic old style interface for PBEQU.
!> Supports s, d, c, z.
!> See also: [[mfi_pbequ]], [[spbequ]], [[dpbequ]], [[cpbequ]], [[zpbequ]].
interface f77_pbequ
!> Original interface for SPBEQU
!> See also: [[mfi_pbequ]], [[pbequ]].
!> SPBEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite band matrix.
pure subroutine spbequ(uplo, n, kd, ab, ldab, s, scond, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: scond
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DPBEQU
!> See also: [[mfi_pbequ]], [[pbequ]].
!> DPBEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite band matrix.
pure subroutine dpbequ(uplo, n, kd, ab, ldab, s, scond, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: scond
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CPBEQU
!> See also: [[mfi_pbequ]], [[pbequ]].
!> CPBEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite band matrix.
pure subroutine cpbequ(uplo, n, kd, ab, ldab, s, scond, amax, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: scond
    real(REAL32), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZPBEQU
!> See also: [[mfi_pbequ]], [[pbequ]].
!> ZPBEQU computes row and column scaling factors to equilibrate
!> a symmetric/Hermitian positive definite band matrix.
pure subroutine zpbequ(uplo, n, kd, ab, ldab, s, scond, amax, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: scond
    real(REAL64), intent(out) :: amax
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
end interface
end module

