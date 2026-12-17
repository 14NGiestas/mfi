module f77_lapack_trcon
    use iso_fortran_env
    implicit none

!> Generic old style interface for TRCON.
!> Supports s, d, c, z.
!> See also: [[mfi_trcon]], [[strcon]], [[dtrcon]], [[ctrcon]], [[ztrcon]].
interface f77_trcon
!> Original interface for STRCON
!> See also: [[mfi_trcon]], [[trcon]].
!> STRCON estimates the reciprocal of the condition number of a
!> triangular matrix.
pure subroutine strcon(norm, uplo, diag, n, a, lda, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DTRCON
!> See also: [[mfi_trcon]], [[trcon]].
!> DTRCON estimates the reciprocal of the condition number of a
!> triangular matrix.
pure subroutine dtrcon(norm, uplo, diag, n, a, lda, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CTRCON
!> See also: [[mfi_trcon]], [[trcon]].
!> CTRCON estimates the reciprocal of the condition number of a
!> triangular matrix.
pure subroutine ctrcon(norm, uplo, diag, n, a, lda, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZTRCON
!> See also: [[mfi_trcon]], [[trcon]].
!> ZTRCON estimates the reciprocal of the condition number of a
!> triangular matrix.
pure subroutine ztrcon(norm, uplo, diag, n, a, lda, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

