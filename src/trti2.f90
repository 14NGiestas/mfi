module f77_lapack_trti2
    use iso_fortran_env
    implicit none

!> Generic old style interface for TRTI2.
!> Supports s, d, c, z.
!> See also: [[mfi_trti2]], [[strti2]], [[dtrti2]], [[ctrti2]], [[ztrti2]].
interface f77_trti2
!> Original interface for STRTI2
!> See also: [[mfi_trti2]], [[trti2]].
!> STRTI2 computes the inverse of a triangular matrix.
pure subroutine strti2(uplo, diag, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DTRTI2
!> See also: [[mfi_trti2]], [[trti2]].
!> DTRTI2 computes the inverse of a triangular matrix.
pure subroutine dtrti2(uplo, diag, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CTRTI2
!> See also: [[mfi_trti2]], [[trti2]].
!> CTRTI2 computes the inverse of a triangular matrix.
pure subroutine ctrti2(uplo, diag, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZTRTI2
!> See also: [[mfi_trti2]], [[trti2]].
!> ZTRTI2 computes the inverse of a triangular matrix.
pure subroutine ztrti2(uplo, diag, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

