module f77_lapack_pptrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for PPTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_pptrf]], [[spptrf]], [[dpptrf]], [[cpptrf]], [[zpptrf]].
interface f77_pptrf
!> Original interface for SPPTRF
!> See also: [[mfi_pptrf]], [[pptrf]].
!> SPPTRF computes the Cholesky factorization of a positive
!> definite matrix in packed storage.
pure subroutine spptrf(uplo, n, ap, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DPPTRF
!> See also: [[mfi_pptrf]], [[pptrf]].
!> DPPTRF computes the Cholesky factorization of a positive
!> definite matrix in packed storage.
pure subroutine dpptrf(uplo, n, ap, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CPPTRF
!> See also: [[mfi_pptrf]], [[pptrf]].
!> CPPTRF computes the Cholesky factorization of a positive
!> definite matrix in packed storage.
pure subroutine cpptrf(uplo, n, ap, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZPPTRF
!> See also: [[mfi_pptrf]], [[pptrf]].
!> ZPPTRF computes the Cholesky factorization of a positive
!> definite matrix in packed storage.
pure subroutine zpptrf(uplo, n, ap, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

