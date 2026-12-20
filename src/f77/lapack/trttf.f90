module f77_lapack_trttf
    use iso_fortran_env
    implicit none

!> Generic old style interface for TRTTF.
!> Supports s, d, c, z.
!> See also: [[mfi_trttf]], [[strttf]], [[dtrttf]], [[ctrttf]], [[ztrttf]].
interface f77_trttf
!> Original interface for STRTTF
!> See also: [[mfi_trttf]], [[trttf]].
!> STRTTF copies a triangular matrix from standard full format
!> to rectangular full packed (RFP) format.
pure subroutine strttf(transr, uplo, n, a, lda, arf, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(out) :: arf(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DTRTTF
!> See also: [[mfi_trttf]], [[trttf]].
!> DTRTTF copies a triangular matrix from standard full format
!> to rectangular full packed (RFP) format.
pure subroutine dtrttf(transr, uplo, n, a, lda, arf, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(out) :: arf(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CTRTTF
!> See also: [[mfi_trttf]], [[trttf]].
!> CTRTTF copies a triangular matrix from standard full format
!> to rectangular full packed (RFP) format.
pure subroutine ctrttf(transr, uplo, n, a, lda, arf, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(out) :: arf(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZTRTTF
!> See also: [[mfi_trttf]], [[trttf]].
!> ZTRTTF copies a triangular matrix from standard full format
!> to rectangular full packed (RFP) format.
pure subroutine ztrttf(transr, uplo, n, a, lda, arf, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(out) :: arf(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

