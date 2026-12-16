module f77_lapack_trttp
    use iso_fortran_env
    implicit none

!> Generic old style interface for TRTTP.
!> Supports s, d, c, z.
!> See also: [[mfi_trttp]], [[strttp]], [[dtrttp]], [[ctrttp]], [[ztrttp]].
interface f77_trttp
!> Original interface for STRTTP
!> See also: [[mfi_trttp]], [[trttp]].
!> STRTTP copies a triangular matrix from full to packed storage.
pure subroutine strttp(uplo, n, a, lda, ap, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(out) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DTRTTP
!> See also: [[mfi_trttp]], [[trttp]].
!> DTRTTP copies a triangular matrix from full to packed storage.
pure subroutine dtrttp(uplo, n, a, lda, ap, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(out) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CTRTTP
!> See also: [[mfi_trttp]], [[trttp]].
!> CTRTTP copies a triangular matrix from full to packed storage.
pure subroutine ctrttp(uplo, n, a, lda, ap, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(out) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZTRTTP
!> See also: [[mfi_trttp]], [[trttp]].
!> ZTRTTP copies a triangular matrix from full to packed storage.
pure subroutine ztrttp(uplo, n, a, lda, ap, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(out) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

