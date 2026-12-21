module f77_lapack_sytf2
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYTF2.
!> Supports s, d.
!> See also: [[mfi_sytf2]], [[ssytf2]], [[dsytf2]].
interface f77_sytf2
!> Original interface for SSYTF2
!> See also: [[mfi_sytf2]], [[sytf2]].
!> SSYTF2 computes the Bunch-Kaufman factorization of a
!> symmetric/Hermitian indefinite matrix (unblocked).
pure subroutine ssytf2(uplo, n, a, lda, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DSYTF2
!> See also: [[mfi_sytf2]], [[sytf2]].
!> DSYTF2 computes the Bunch-Kaufman factorization of a
!> symmetric/Hermitian indefinite matrix (unblocked).
pure subroutine dsytf2(uplo, n, a, lda, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

