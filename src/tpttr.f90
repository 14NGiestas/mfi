module f77_lapack_tpttr
    use iso_fortran_env
    implicit none

!> Generic old style interface for TPTTR.
!> Supports s, d, c, z.
!> See also: [[mfi_tpttr]], [[stpttr]], [[dtpttr]], [[ctpttr]], [[ztpttr]].
interface f77_tpttr
!> Original interface for STPTTR
!> See also: [[mfi_tpttr]], [[tpttr]].
!> STPTTR copies a triangular matrix from packed to full storage.
pure subroutine stpttr(uplo, n, ap, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(out) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DTPTTR
!> See also: [[mfi_tpttr]], [[tpttr]].
!> DTPTTR copies a triangular matrix from packed to full storage.
pure subroutine dtpttr(uplo, n, ap, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(out) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CTPTTR
!> See also: [[mfi_tpttr]], [[tpttr]].
!> CTPTTR copies a triangular matrix from packed to full storage.
pure subroutine ctpttr(uplo, n, ap, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ap(*)
    complex(REAL32), intent(out) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZTPTTR
!> See also: [[mfi_tpttr]], [[tpttr]].
!> ZTPTTR copies a triangular matrix from packed to full storage.
pure subroutine ztpttr(uplo, n, ap, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: ap(*)
    complex(REAL64), intent(out) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

