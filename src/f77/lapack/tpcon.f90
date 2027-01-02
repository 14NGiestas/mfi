module f77_lapack_tpcon
    use iso_fortran_env
    implicit none

!> Generic old style interface for TPCON.
!> Supports s, d, c, z.
!> See also: [[mfi_tpcon]], [[stpcon]], [[dtpcon]], [[ctpcon]], [[ztpcon]].
interface f77_tpcon
!> Original interface for STPCON
!> See also: [[mfi_tpcon]], [[tpcon]].
!> STPCON estimates the reciprocal of the condition number of a
!> packed triangular matrix.
pure subroutine stpcon(norm, uplo, diag, n, ap, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL32), intent(in) :: ap(*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DTPCON
!> See also: [[mfi_tpcon]], [[tpcon]].
!> DTPCON estimates the reciprocal of the condition number of a
!> packed triangular matrix.
pure subroutine dtpcon(norm, uplo, diag, n, ap, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL64), intent(in) :: ap(*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CTPCON
!> See also: [[mfi_tpcon]], [[tpcon]].
!> CTPCON estimates the reciprocal of the condition number of a
!> packed triangular matrix.
pure subroutine ctpcon(norm, uplo, diag, n, ap, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL32), intent(in) :: ap(*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZTPCON
!> See also: [[mfi_tpcon]], [[tpcon]].
!> ZTPCON estimates the reciprocal of the condition number of a
!> packed triangular matrix.
pure subroutine ztpcon(norm, uplo, diag, n, ap, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL64), intent(in) :: ap(*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

