module f77_lapack_tfttr
    use iso_fortran_env
    implicit none

!> Generic old style interface for TFTTR.
!> Supports s, d, c, z.
!> See also: [[mfi_tfttr]], [[stfttr]], [[dtfttr]], [[ctfttr]], [[ztfttr]].
interface f77_tfttr
!> Original interface for STFTTR
!> See also: [[mfi_tfttr]], [[tfttr]].
!> STFTTR copies a triangular matrix from RFP to full storage.
pure subroutine stfttr(transr, uplo, n, arf, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: arf(*)
    real(REAL32), intent(out) :: a(lda,*)
    integer, intent(in) :: lda
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DTFTTR
!> See also: [[mfi_tfttr]], [[tfttr]].
!> DTFTTR copies a triangular matrix from RFP to full storage.
pure subroutine dtfttr(transr, uplo, n, arf, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: arf(*)
    real(REAL64), intent(out) :: a(lda,*)
    integer, intent(in) :: lda
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CTFTTR
!> See also: [[mfi_tfttr]], [[tfttr]].
!> CTFTTR copies a triangular matrix from RFP to full storage.
pure subroutine ctfttr(transr, uplo, n, arf, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: arf(*)
    complex(REAL32), intent(out) :: a(lda,*)
    integer, intent(in) :: lda
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZTFTTR
!> See also: [[mfi_tfttr]], [[tfttr]].
!> ZTFTTR copies a triangular matrix from RFP to full storage.
pure subroutine ztfttr(transr, uplo, n, arf, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: arf(*)
    complex(REAL64), intent(out) :: a(lda,*)
    integer, intent(in) :: lda
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

