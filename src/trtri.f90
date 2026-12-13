module f77_lapack_trtri
    use iso_fortran_env
    implicit none

!> Generic old style interface for TRTRI.
!> Supports s, d, c, z.
!> See also: [[mfi_trtri]], [[strtri]], [[dtrtri]], [[ctrtri]], [[ztrtri]].
interface f77_trtri
!> Original interface for STRTRI
!> See also: [[mfi_trtri]], [[trtri]].
!> STRTRI computes the inverse of a triangular matrix.
pure subroutine strtri(uplo, diag, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DTRTRI
!> See also: [[mfi_trtri]], [[trtri]].
!> DTRTRI computes the inverse of a triangular matrix.
pure subroutine dtrtri(uplo, diag, n, a, lda, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: diag
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CTRTRI
!> See also: [[mfi_trtri]], [[trtri]].
!> CTRTRI computes the inverse of a triangular matrix.
pure subroutine ctrtri(uplo, diag, n, a, lda, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: diag
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZTRTRI
!> See also: [[mfi_trtri]], [[trtri]].
!> ZTRTRI computes the inverse of a triangular matrix.
pure subroutine ztrtri(uplo, diag, n, a, lda, info)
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

