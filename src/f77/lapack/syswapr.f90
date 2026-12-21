module f77_lapack_syswapr
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYSWAPR.
!> Supports s, d.
!> See also: [[mfi_syswapr]], [[ssyswapr]], [[dsyswapr]].
interface f77_syswapr
!> Original interface for SSYSWAPR
!> See also: [[mfi_syswapr]], [[syswapr]].
!> SSYSWAPR applies an elementary permutation to the rows and
!> columns of a Hermitian (symmetric) matrix.
pure subroutine ssyswapr(uplo, n, a, lda, i1, i2)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: i1
    integer, intent(in) :: i2
end subroutine
!> Original interface for DSYSWAPR
!> See also: [[mfi_syswapr]], [[syswapr]].
!> DSYSWAPR applies an elementary permutation to the rows and
!> columns of a Hermitian (symmetric) matrix.
pure subroutine dsyswapr(uplo, n, a, lda, i1, i2)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: i1
    integer, intent(in) :: i2
end subroutine
end interface
end module

