module f77_lapack_sygst
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYGST.
!> Supports s, d.
!> See also: [[mfi_sygst]], [[ssygst]], [[dsygst]].
interface f77_sygst
!> Original interface for SSYGST
!> See also: [[mfi_sygst]], [[sygst]].
!> SSYGST reduces a symmetric/Hermitian positive-definite
!> generalized eigenproblem to standard form.
pure subroutine ssygst(itype, uplo, n, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(in) :: b(ldb,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSYGST
!> See also: [[mfi_sygst]], [[sygst]].
!> DSYGST reduces a symmetric/Hermitian positive-definite
!> generalized eigenproblem to standard form.
pure subroutine dsygst(itype, uplo, n, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(in) :: b(ldb,*)
    integer, intent(out) :: info
end subroutine
end interface
end module

