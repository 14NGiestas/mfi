module f77_lapack_tpttf
    use iso_fortran_env
    implicit none

!> Generic old style interface for TPTTF.
!> Supports s, d, c, z.
!> See also: [[mfi_tpttf]], [[stpttf]], [[dtpttf]], [[ctpttf]], [[ztpttf]].
interface f77_tpttf
!> Original interface for STPTTF
!> See also: [[mfi_tpttf]], [[tpttf]].
!> STPTTF copies a triangular matrix from packed to RFP storage.
pure subroutine stpttf(transr, uplo, n, ap, arf, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(out) :: arf(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DTPTTF
!> See also: [[mfi_tpttf]], [[tpttf]].
!> DTPTTF copies a triangular matrix from packed to RFP storage.
pure subroutine dtpttf(transr, uplo, n, ap, arf, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(out) :: arf(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CTPTTF
!> See also: [[mfi_tpttf]], [[tpttf]].
!> CTPTTF copies a triangular matrix from packed to RFP storage.
pure subroutine ctpttf(transr, uplo, n, ap, arf, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ap(*)
    complex(REAL32), intent(out) :: arf(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZTPTTF
!> See also: [[mfi_tpttf]], [[tpttf]].
!> ZTPTTF copies a triangular matrix from packed to RFP storage.
pure subroutine ztpttf(transr, uplo, n, ap, arf, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: transr
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: ap(*)
    complex(REAL64), intent(out) :: arf(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

