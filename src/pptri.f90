module f77_lapack_pptri
    use iso_fortran_env
    implicit none

!> Generic old style interface for PPTRI.
!> Supports s, d, c, z.
!> See also: [[mfi_pptri]], [[spptri]], [[dpptri]], [[cpptri]], [[zpptri]].
interface f77_pptri
!> Original interface for SPPTRI
!> See also: [[mfi_pptri]], [[pptri]].
!> SPPTRI computes the inverse of a positive definite matrix in
!> packed storage, using the Cholesky factorization from ?pptrf.
pure subroutine spptri(uplo, n, ap, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DPPTRI
!> See also: [[mfi_pptri]], [[pptri]].
!> DPPTRI computes the inverse of a positive definite matrix in
!> packed storage, using the Cholesky factorization from ?pptrf.
pure subroutine dpptri(uplo, n, ap, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CPPTRI
!> See also: [[mfi_pptri]], [[pptri]].
!> CPPTRI computes the inverse of a positive definite matrix in
!> packed storage, using the Cholesky factorization from ?pptrf.
pure subroutine cpptri(uplo, n, ap, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZPPTRI
!> See also: [[mfi_pptri]], [[pptri]].
!> ZPPTRI computes the inverse of a positive definite matrix in
!> packed storage, using the Cholesky factorization from ?pptrf.
pure subroutine zpptri(uplo, n, ap, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

