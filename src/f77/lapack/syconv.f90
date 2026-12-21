module f77_lapack_syconv
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYCONV.
!> Supports s, d, c, z.
!> See also: [[mfi_syconv]], [[ssyconv]], [[dsyconv]], [[csyconv]], [[zsyconv]].
interface f77_syconv
!> Original interface for SSYCONV
!> See also: [[mfi_syconv]], [[syconv]].
!> SSYCONV converts between the LU-like factorization and the
!> L D L^T representation, or reverts it.
pure subroutine ssyconv(uplo, way, n, a, lda, ipiv, e, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: way
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DSYCONV
!> See also: [[mfi_syconv]], [[syconv]].
!> DSYCONV converts between the LU-like factorization and the
!> L D L^T representation, or reverts it.
pure subroutine dsyconv(uplo, way, n, a, lda, ipiv, e, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: way
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CSYCONV
!> See also: [[mfi_syconv]], [[syconv]].
!> CSYCONV converts between the LU-like factorization and the
!> L D L^T representation, or reverts it.
pure subroutine csyconv(uplo, way, n, a, lda, ipiv, e, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: way
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZSYCONV
!> See also: [[mfi_syconv]], [[syconv]].
!> ZSYCONV converts between the LU-like factorization and the
!> L D L^T representation, or reverts it.
pure subroutine zsyconv(uplo, way, n, a, lda, ipiv, e, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: way
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

