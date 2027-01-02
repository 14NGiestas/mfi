module f77_lapack_tbcon
    use iso_fortran_env
    implicit none

!> Generic old style interface for TBCON.
!> Supports s, d, c, z.
!> See also: [[mfi_tbcon]], [[stbcon]], [[dtbcon]], [[ctbcon]], [[ztbcon]].
interface f77_tbcon
!> Original interface for STBCON
!> See also: [[mfi_tbcon]], [[tbcon]].
!> STBCON estimates the reciprocal of the condition number of a
!> triangular band matrix.
pure subroutine stbcon(norm, uplo, diag, n, kd, ab, ldab, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DTBCON
!> See also: [[mfi_tbcon]], [[tbcon]].
!> DTBCON estimates the reciprocal of the condition number of a
!> triangular band matrix.
pure subroutine dtbcon(norm, uplo, diag, n, kd, ab, ldab, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CTBCON
!> See also: [[mfi_tbcon]], [[tbcon]].
!> CTBCON estimates the reciprocal of the condition number of a
!> triangular band matrix.
pure subroutine ctbcon(norm, uplo, diag, n, kd, ab, ldab, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL32), intent(in) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZTBCON
!> See also: [[mfi_tbcon]], [[tbcon]].
!> ZTBCON estimates the reciprocal of the condition number of a
!> triangular band matrix.
pure subroutine ztbcon(norm, uplo, diag, n, kd, ab, ldab, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL64), intent(in) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
end interface
end module

