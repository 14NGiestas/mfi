module f77_lapack_sytri
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYTRI.
!> Supports s, d.
!> See also: [[mfi_sytri]], [[ssytri]], [[dsytri]].
interface f77_sytri
!> Original interface for SSYTRI
!> See also: [[mfi_sytri]], [[sytri]].
!> SSYTRI computes the inverse of a symmetric/Hermitian indefinite
!> matrix using the factorization from ?sytrf/?hetrf.
pure subroutine ssytri(uplo, n, a, lda, ipiv, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DSYTRI
!> See also: [[mfi_sytri]], [[sytri]].
!> DSYTRI computes the inverse of a symmetric/Hermitian indefinite
!> matrix using the factorization from ?sytrf/?hetrf.
pure subroutine dsytri(uplo, n, a, lda, ipiv, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(in) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

