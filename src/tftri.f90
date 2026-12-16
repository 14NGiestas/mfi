module f77_lapack_tftri
    use iso_fortran_env
    implicit none

!> Generic old style interface for TFTRI.
!> Supports s, d, c, z.
!> See also: [[mfi_tftri]], [[stftri]], [[dtftri]], [[ctftri]], [[ztftri]].
interface f77_tftri
!> Original interface for STFTRI
!> See also: [[mfi_tftri]], [[tftri]].
!> STFTRI computes the inverse of a triangular matrix in RFP storage.
pure subroutine stftri(transr, uplo, diag, n, a, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL32), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DTFTRI
!> See also: [[mfi_tftri]], [[tftri]].
!> DTFTRI computes the inverse of a triangular matrix in RFP storage.
pure subroutine dtftri(transr, uplo, diag, n, a, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL64), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CTFTRI
!> See also: [[mfi_tftri]], [[tftri]].
!> CTFTRI computes the inverse of a triangular matrix in RFP storage.
pure subroutine ctftri(transr, uplo, diag, n, a, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL32), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZTFTRI
!> See also: [[mfi_tftri]], [[tftri]].
!> ZTFTRI computes the inverse of a triangular matrix in RFP storage.
pure subroutine ztftri(transr, uplo, diag, n, a, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL64), intent(inout) :: a(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

