module f77_lapack_sytrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYTRS.
!> Supports s, d.
!> See also: [[mfi_sytrs]], [[ssytrs]], [[dsytrs]].
interface f77_sytrs
!> Original interface for SSYTRS
!> See also: [[mfi_sytrs]], [[sytrs]].
!> SSYTRS solves a symmetric/Hermitian indefinite system using the
!> factorization computed by ?sytrf/?hetrf.
pure subroutine ssytrs(uplo, n, nrhs, a, lda, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DSYTRS
!> See also: [[mfi_sytrs]], [[sytrs]].
!> DSYTRS solves a symmetric/Hermitian indefinite system using the
!> factorization computed by ?sytrf/?hetrf.
pure subroutine dsytrs(uplo, n, nrhs, a, lda, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
end interface
end module

