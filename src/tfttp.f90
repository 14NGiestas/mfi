module f77_lapack_tfttp
    use iso_fortran_env
    implicit none

!> Generic old style interface for TFTTP.
!> Supports s, d, c, z.
!> See also: [[mfi_tfttp]], [[stfttp]], [[dtfttp]], [[ctfttp]], [[ztfttp]].
interface f77_tfttp
!> Original interface for STFTTP
!> See also: [[mfi_tfttp]], [[tfttp]].
!> STFTTP copies a triangular matrix from RFP to packed storage.
pure subroutine stfttp(transr, uplo, n, arf, ap, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: arf(*)
    real(REAL32), intent(out) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DTFTTP
!> See also: [[mfi_tfttp]], [[tfttp]].
!> DTFTTP copies a triangular matrix from RFP to packed storage.
pure subroutine dtfttp(transr, uplo, n, arf, ap, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: arf(*)
    real(REAL64), intent(out) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CTFTTP
!> See also: [[mfi_tfttp]], [[tfttp]].
!> CTFTTP copies a triangular matrix from RFP to packed storage.
pure subroutine ctfttp(transr, uplo, n, arf, ap, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: arf(*)
    complex(REAL32), intent(out) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZTFTTP
!> See also: [[mfi_tfttp]], [[tfttp]].
!> ZTFTTP copies a triangular matrix from RFP to packed storage.
pure subroutine ztfttp(transr, uplo, n, arf, ap, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: arf(*)
    complex(REAL64), intent(out) :: ap(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

