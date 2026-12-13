module f77_lapack_posv
    use iso_fortran_env
    implicit none

!> Generic old style interface for POSV.
!> Supports s, d, c, z.
!> See also: [[mfi_posv]], [[sposv]], [[dposv]], [[cposv]], [[zposv]].
interface f77_posv
!> Original interface for SPOSV
!> See also: [[mfi_posv]], [[posv]].
!> SPOSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric/Hermitian positive definite matrix.
pure subroutine sposv(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPOSV
!> See also: [[mfi_posv]], [[posv]].
!> DPOSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric/Hermitian positive definite matrix.
pure subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPOSV
!> See also: [[mfi_posv]], [[posv]].
!> CPOSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric/Hermitian positive definite matrix.
pure subroutine cposv(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPOSV
!> See also: [[mfi_posv]], [[posv]].
!> ZPOSV computes the solution to a system of linear equations
!> \( A X = B \), where A is a symmetric/Hermitian positive definite matrix.
pure subroutine zposv(uplo, n, nrhs, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
end subroutine
end interface
end module

